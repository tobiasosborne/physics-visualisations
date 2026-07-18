// MFEM 4.9 adapter for governed browser samples of authoritative A/B fields.
//
// The native MFEM mesh and GridFunctions remain authoritative.  This adapter
// evaluates each GridFunction once at the reference-tetrahedron barycentre and
// writes both float64 analysis probes and their float32 render copies.  It does
// not project, average, smooth, rescale, trace, or solve a field.

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>

#ifndef PV_MFEM_COMMIT
#error "PV_MFEM_COMMIT must name the pinned MFEM source revision"
#endif

#ifndef PV_SAMPLER_SOURCE_SHA256
#error "PV_SAMPLER_SOURCE_SHA256 must hash this adapter source"
#endif

using namespace mfem;

namespace
{

constexpr const char *kContractVersion = "mfem-viewer-sampler/v0";

bool IsLittleEndian()
{
   const std::uint16_t value = 1;
   return *reinterpret_cast<const std::uint8_t *>(&value) == 1;
}

std::string JsonString(const std::string &value)
{
   std::ostringstream result;
   result << '"';
   for (const char character : value)
   {
      switch (character)
      {
         case '"': result << "\\\""; break;
         case '\\': result << "\\\\"; break;
         case '\n': result << "\\n"; break;
         case '\r': result << "\\r"; break;
         case '\t': result << "\\t"; break;
         default:
            MFEM_VERIFY(static_cast<unsigned char>(character) >= 0x20,
                        "unexpected control byte in JSON string");
            result << character;
      }
   }
   result << '"';
   return result.str();
}

template <typename T>
void WriteScalar(std::ofstream &output, const T value)
{
   output.write(reinterpret_cast<const char *>(&value), sizeof(T));
   MFEM_VERIFY(output.good(), "binary browser-artifact write failed");
}

std::ofstream BinaryOutput(const std::filesystem::path &path)
{
   std::ofstream output(path, std::ios::binary | std::ios::trunc);
   MFEM_VERIFY(output.good(), "could not create binary browser artifact");
   return output;
}

float CheckedFloat(const real_t value)
{
   MFEM_VERIFY(std::isfinite(value), "non-finite float64 sample");
   MFEM_VERIFY(std::abs(value) <= std::numeric_limits<float>::max(),
               "float64 sample overflows float32 render storage");
   const float converted = static_cast<float>(value);
   MFEM_VERIFY(std::isfinite(converted), "non-finite float32 render sample");
   return converted;
}

void RequireField(const GridFunction &field, const bool nedelec)
{
   MFEM_VERIFY(field.VectorDim() == 3,
               "viewer sampling requires a Cartesian three-vector field");
   const FiniteElementCollection *collection = field.FESpace()->FEColl();
   MFEM_VERIFY(collection != nullptr, "GridFunction has no FE collection");
   if (nedelec)
   {
      MFEM_VERIFY(dynamic_cast<const ND_FECollection *>(collection) != nullptr,
                  "A is not a Nedelec H(curl) GridFunction");
   }
   else
   {
      MFEM_VERIFY(dynamic_cast<const RT_FECollection *>(collection) != nullptr,
                  "B is not a Raviart-Thomas H(div) GridFunction");
   }
}

void WriteMeshArtifacts(Mesh &mesh, const std::filesystem::path &output_path)
{
   auto positions64 = BinaryOutput(output_path / "mesh.positions.f64le");
   auto positions32 = BinaryOutput(output_path / "mesh.positions.f32le");
   for (int node = 0; node < mesh.GetNV(); ++node)
   {
      const real_t *position = mesh.GetVertex(node);
      for (int component = 0; component < 3; ++component)
      {
         WriteScalar(positions64, static_cast<double>(position[component]));
         WriteScalar(positions32, CheckedFloat(position[component]));
      }
   }

   auto cells = BinaryOutput(output_path / "mesh.tetrahedra.u32le");
   auto attributes = BinaryOutput(output_path / "mesh.attributes.u32le");
   auto centers = BinaryOutput(output_path / "mesh.cell-centers.f64le");
   Array<int> vertices;
   for (int element = 0; element < mesh.GetNE(); ++element)
   {
      MFEM_VERIFY(mesh.GetElementBaseGeometry(element) == Geometry::TETRAHEDRON,
                  "viewer sampling v0 accepts tetrahedra only");
      mesh.GetElementVertices(element, vertices);
      MFEM_VERIFY(vertices.Size() == 4, "tetrahedron does not have four vertices");
      real_t center[3] = {0.0, 0.0, 0.0};
      for (int local = 0; local < 4; ++local)
      {
         MFEM_VERIFY(vertices[local] >= 0 && vertices[local] < mesh.GetNV(),
                     "tetrahedron contains an invalid node index");
         WriteScalar(cells, static_cast<std::uint32_t>(vertices[local]));
         const real_t *position = mesh.GetVertex(vertices[local]);
         for (int component = 0; component < 3; ++component)
         {
            center[component] += position[component] / 4.0;
         }
      }
      const int attribute = mesh.GetAttribute(element);
      MFEM_VERIFY(attribute > 0, "cell physical attribute must be positive");
      WriteScalar(attributes, static_cast<std::uint32_t>(attribute));
      for (const real_t value : center)
      {
         WriteScalar(centers, static_cast<double>(value));
      }
   }
}

void WriteFieldArtifacts(const GridFunction &field, Mesh &mesh,
                         const std::filesystem::path &analysis_path,
                         const std::filesystem::path &render_path)
{
   auto analysis = BinaryOutput(analysis_path);
   auto render = BinaryOutput(render_path);
   Vector value;
   for (int element = 0; element < mesh.GetNE(); ++element)
   {
      const Geometry::Type geometry = mesh.GetElementBaseGeometry(element);
      const IntegrationPoint &center = Geometries.GetCenter(geometry);
      field.GetVectorValue(element, center, value);
      MFEM_VERIFY(value.Size() == 3, "sampled GridFunction is not a three-vector");
      for (int component = 0; component < 3; ++component)
      {
         WriteScalar(analysis, static_cast<double>(value[component]));
         WriteScalar(render, CheckedFloat(value[component]));
      }
   }
}

void WriteObservables(const std::filesystem::path &path, const Mesh &mesh,
                      const GridFunction &a, const GridFunction &b)
{
   std::ofstream output(path);
   MFEM_VERIFY(output.good(), "could not create sampler observables");
   output << std::setprecision(17)
          << "{\n"
          << "  \"schema_version\": \"mfem-viewer-sampler-observables/v0\",\n"
          << "  \"adapter_contract\": " << JsonString(kContractVersion) << ",\n"
          << "  \"adapter_source_sha256\": "
          << JsonString(PV_SAMPLER_SOURCE_SHA256) << ",\n"
          << "  \"mfem\": {\"version\": " << JsonString(MFEM_VERSION_STRING)
          << ", \"commit\": " << JsonString(PV_MFEM_COMMIT)
          << ", \"scalar\": \"float64\"},\n"
          << "  \"mesh\": {\"dimension\": " << mesh.Dimension()
          << ", \"space_dimension\": " << mesh.SpaceDimension()
          << ", \"node_count\": " << mesh.GetNV()
          << ", \"cell_count\": " << mesh.GetNE()
          << ", \"element\": \"tetrahedron\", \"geometry_order\": 1},\n"
          << "  \"fields\": {\n"
          << "    \"magnetic_vector_potential\": {\"finite_element_collection\": "
          << JsonString(a.FESpace()->FEColl()->Name())
          << ", \"vector_dimension\": 3, \"sample_count\": " << mesh.GetNE()
          << "},\n"
          << "    \"magnetic_flux_density\": {\"finite_element_collection\": "
          << JsonString(b.FESpace()->FEColl()->Name())
          << ", \"vector_dimension\": 3, \"sample_count\": " << mesh.GetNE()
          << "}\n"
          << "  },\n"
          << "  \"operations\": {\"solve_performed\": false, "
             "\"projection_performed\": false, \"averaging_performed\": false, "
             "\"rescaling_performed\": false, \"field_lines_generated\": false}\n"
          << "}\n";
   MFEM_VERIFY(output.good(), "sampler observables write failed");
}

} // namespace

int main(int argc, char *argv[])
{
   if (argc == 2 && std::string(argv[1]) == "--describe")
   {
      std::cout << "{\"adapter_contract\":\"" << kContractVersion
                << "\",\"adapter_source_sha256\":\""
                << PV_SAMPLER_SOURCE_SHA256 << "\",\"mfem_version\":\""
                << MFEM_VERSION_STRING << "\",\"mfem_commit\":\""
                << PV_MFEM_COMMIT
                << "\",\"scalar\":\"float64\",\"mpi_ranks\":1}\n";
      return 0;
   }

   const char *mesh_path = "";
   const char *a_path = "";
   const char *b_path = "";
   const char *output_directory = "";
   OptionsParser options(argc, argv);
   options.AddOption(&mesh_path, "-m", "--mesh", "Authoritative serial MFEM mesh.");
   options.AddOption(&a_path, "-a", "--a-grid-function", "Authoritative A GridFunction.");
   options.AddOption(&b_path, "-b", "--b-grid-function", "Authoritative B GridFunction.");
   options.AddOption(&output_directory, "-o", "--output-directory", "Existing empty output directory.");
   options.Parse();
   if (!options.Good())
   {
      options.PrintUsage(std::cerr);
      return 2;
   }

   MFEM_VERIFY(IsLittleEndian(), "v0 browser binary contract requires little endian");
   static_assert(sizeof(real_t) == sizeof(double),
                 "v0 analysis contract requires double-precision MFEM real_t");
   const std::filesystem::path output_path(output_directory);
   MFEM_VERIFY(!std::string(mesh_path).empty() && !std::string(a_path).empty() &&
               !std::string(b_path).empty() && !std::string(output_directory).empty(),
               "all sampler paths are required");
   MFEM_VERIFY(std::filesystem::is_directory(output_path),
               "sampler output directory does not exist");

   std::ifstream mesh_input(mesh_path);
   MFEM_VERIFY(mesh_input.good(), "could not open authoritative MFEM mesh");
   Mesh mesh(mesh_input, 1, 1, true);
   MFEM_VERIFY(mesh.Dimension() == 3 && mesh.SpaceDimension() == 3,
               "viewer sampling requires a Cartesian 3D mesh");
   MFEM_VERIFY(mesh.GetNodes() == nullptr,
               "v0 accepts first-order mesh geometry only");

   std::ifstream a_input(a_path);
   std::ifstream b_input(b_path);
   MFEM_VERIFY(a_input.good() && b_input.good(),
               "could not open authoritative A/B GridFunctions");
   GridFunction a(&mesh, a_input);
   GridFunction b(&mesh, b_input);
   RequireField(a, true);
   RequireField(b, false);

   WriteMeshArtifacts(mesh, output_path);
   WriteFieldArtifacts(a, mesh, output_path / "A.cells.f64le",
                       output_path / "A.cells.f32le");
   WriteFieldArtifacts(b, mesh, output_path / "B.cells.f64le",
                       output_path / "B.cells.f32le");
   WriteObservables(output_path / "sampler-observables.json", mesh, a, b);
   return 0;
}
