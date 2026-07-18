// Read-only compatible-observable postprocessor for the periodic coaxial
// straight-conductor v1 contract.
//
// This binary does not mesh, assemble, or solve Tesla's curl-curl problem and
// never changes a GridFunction. It consumes an already produced conformal
// periodic MFEM mesh and its H(curl) H and H(div) B GridFunctions. Current is
// observed only as a conformal face flux of discrete curl(H) in H(div). B is
// observed only by conformal face fluxes and element-volume quadrature.

// The source is intentionally separate from straight_conductor_adapter.cpp;
// v0 and its invalid point-sampled acceptance observables remain immutable.

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <set>
#include <string>
#include <vector>

using namespace mfem;

namespace
{

constexpr real_t mu0 = 1.2566370614359173e-6;
constexpr real_t inner_radius = 0.1;
constexpr real_t return_inner_radius = 0.2;
constexpr real_t return_outer_radius = 0.3;
constexpr real_t current = 1.0;
constexpr real_t periodic_length = 0.4;
constexpr real_t shell_min = 0.12;
constexpr real_t shell_max = 0.18;
constexpr int recovery_iteration_limit = 500;
constexpr real_t recovery_tolerance = 1.0e-12;
constexpr real_t coordinate_tolerance = 1.0e-12;

struct RecoveryAudit
{
   int iterations;
   bool exhausted;
   bool converged;
   real_t relative_residual;
};

struct SurfaceDefinition
{
   std::string id;
   bool disk;
   real_t plane;
   real_t radial_or_x_min;
   real_t x_max;
   real_t z_min;
   real_t z_max;
   int normal_axis;
};

struct SurfaceAudit
{
   SurfaceDefinition definition;
   std::vector<int> faces;
   std::set<int> owner_attributes;
   real_t orientation_dot_min = 1.0;
   real_t area = 0.0;
};

struct Norms
{
   real_t error;
   real_t reference;
   real_t numeric;
};

void WriteBool(std::ostream &output, bool value)
{
   output << (value ? "true" : "false");
}

GridFunction LoadGridFunction(Mesh &mesh, const std::filesystem::path &path)
{
   std::ifstream input(path);
   MFEM_VERIFY(input.good(), "could not open GridFunction");
   return GridFunction(&mesh, input);
}

real_t EnclosedCurrent(real_t radius)
{
   if (radius <= 0.0) { return 0.0; }
   if (radius < inner_radius)
   {
      const real_t u = radius * radius / (inner_radius * inner_radius);
      return current * (1.0 - std::pow(1.0 - u, 3));
   }
   if (radius <= return_inner_radius) { return current; }
   if (radius < return_outer_radius)
   {
      const real_t denominator =
         return_outer_radius * return_outer_radius -
         return_inner_radius * return_inner_radius;
      const real_t u =
         (radius * radius - return_inner_radius * return_inner_radius) /
         denominator;
      return current * (1.0 - 3.0 * u * u + 2.0 * u * u * u);
   }
   return 0.0;
}

void ExactMagneticFluxDensity(const Vector &position, Vector &field)
{
   field.SetSize(3);
   field = 0.0;
   const real_t radius = std::hypot(position(0), position(1));
   if (radius <= std::numeric_limits<real_t>::epsilon()) { return; }
   const real_t magnitude =
      mu0 * EnclosedCurrent(radius) /
      (2.0 * std::acos(-1.0) * radius);
   field(0) = -magnitude * position(1) / radius;
   field(1) = magnitude * position(0) / radius;
}

RecoveryAudit AuditHRecovery(Mesh &mesh,
                             GridFunction &h,
                             GridFunction &b)
{
   FiniteElementSpace *h_space = h.FESpace();
   MFEM_VERIFY(h_space != nullptr && b.FESpace() != nullptr,
               "H and B must own finite-element spaces");
   MFEM_VERIFY(h_space->GetMesh() == &mesh && b.FESpace()->GetMesh() == &mesh,
               "H and B must use the audited mesh");

   BilinearForm mass(h_space);
   mass.AddDomainIntegrator(new VectorFEMassIntegrator());
   mass.Assemble();
   mass.Finalize();

   VectorGridFunctionCoefficient b_coefficient(&b);
   ConstantCoefficient inverse_mu(1.0 / mu0);
   ScalarVectorProductCoefficient rhs_coefficient(inverse_mu, b_coefficient);
   LinearForm rhs(h_space);
   rhs.AddDomainIntegrator(new VectorFEDomainLFIntegrator(rhs_coefficient));
   rhs.Assemble();

   SparseMatrix &matrix = mass.SpMat();
   Vector stored_h(h.Size());
   stored_h = h;
   Vector residual(rhs.Size());
   matrix.Mult(stored_h, residual);
   residual -= rhs;
   const real_t relative_residual =
      residual.Norml2() /
      std::max(rhs.Norml2(), std::numeric_limits<real_t>::min());

   GSSmoother preconditioner(matrix);
   CGSolver pcg;
   pcg.SetOperator(matrix);
   pcg.SetPreconditioner(preconditioner);
   pcg.SetRelTol(recovery_tolerance);
   pcg.SetAbsTol(0.0);
   pcg.SetMaxIter(recovery_iteration_limit);
   pcg.SetPrintLevel(0);
   Vector recovered(h.Size());
   recovered = 0.0;
   pcg.Mult(rhs, recovered);
   return {pcg.GetNumIterations(),
           pcg.GetNumIterations() >= recovery_iteration_limit,
           pcg.GetConverged(), relative_residual};
}

GridFunction DiscreteCurlH(GridFunction &h,
                           GridFunction &b_template)
{
   FiniteElementSpace *h_space = h.FESpace();
   FiniteElementSpace *b_space = b_template.FESpace();
   MFEM_VERIFY(h_space != nullptr && b_space != nullptr,
               "curl input/output spaces are missing");
   DiscreteLinearOperator curl(h_space, b_space);
   curl.AddDomainInterpolator(new CurlInterpolator());
   curl.Assemble();
   curl.Finalize();
   GridFunction curl_h(b_space);
   curl.Mult(h, curl_h);
   return curl_h;
}

bool VertexOnSurface(const Vector &vertex, const SurfaceDefinition &surface)
{
   if (surface.disk)
   {
      return std::abs(vertex(2) - surface.plane) <= coordinate_tolerance &&
             vertex(0) * vertex(0) + vertex(1) * vertex(1) <=
                surface.radial_or_x_min * surface.radial_or_x_min +
                coordinate_tolerance;
   }
   return std::abs(vertex(1) - surface.plane) <= coordinate_tolerance &&
          vertex(0) >= surface.radial_or_x_min - coordinate_tolerance &&
          vertex(0) <= surface.x_max + coordinate_tolerance &&
          vertex(2) >= surface.z_min - coordinate_tolerance &&
          vertex(2) <= surface.z_max + coordinate_tolerance;
}

int ExpectedRegionAttribute(real_t radius)
{
   if (radius < inner_radius - coordinate_tolerance) { return 2; }
   if (radius > return_inner_radius + coordinate_tolerance &&
       radius < return_outer_radius - coordinate_tolerance)
   {
      return 3;
   }
   return 1;
}

SurfaceAudit FindSurface(Mesh &mesh, const SurfaceDefinition &definition)
{
   SurfaceAudit result;
   result.definition = definition;
   Vector positive_normal(3);
   positive_normal = 0.0;
   positive_normal(definition.normal_axis) = 1.0;
   for (int face = 0; face < mesh.GetNumFaces(); ++face)
   {
      Array<int> vertices;
      mesh.GetFaceVertices(face, vertices);
      bool selected = vertices.Size() >= 3;
      for (int i = 0; i < vertices.Size() && selected; ++i)
      {
         selected = VertexOnSurface(
            Vector(mesh.GetVertex(vertices[i]), 3), definition);
      }
      if (!selected) { continue; }

      int element1 = -1;
      int element2 = -1;
      mesh.GetFaceElements(face, &element1, &element2);
      MFEM_VERIFY(element1 >= 0 && element2 >= 0,
                  "conformal observation surface is an MFEM boundary");
      const int attribute1 = mesh.GetAttribute(element1);
      const int attribute2 = mesh.GetAttribute(element2);
      MFEM_VERIFY(attribute1 == attribute2,
                  "observation face owners have different radial regions");

      FaceElementTransformations *transformations =
         mesh.GetFaceElementTransformations(face);
      MFEM_VERIFY(transformations != nullptr,
                  "conformal observation face lacks transformations");
      const IntegrationPoint &centre =
         Geometries.GetCenter(transformations->FaceGeom);
      transformations->Face->SetIntPoint(&centre);
      Vector position(3);
      transformations->Face->Transform(centre, position);
      const int expected_attribute =
         ExpectedRegionAttribute(std::hypot(position(0), position(1)));
      MFEM_VERIFY(attribute1 == expected_attribute,
                  "observation face owner disagrees with radial region");
      Vector normal(3);
      CalcOrtho(transformations->Face->Jacobian(), normal);
      const real_t normal_norm = normal.Norml2();
      MFEM_VERIFY(normal_norm > 0.0, "observation face has zero normal");
      result.orientation_dot_min = std::min(
         result.orientation_dot_min,
         std::abs(normal * positive_normal) / normal_norm);
      result.owner_attributes.insert(attribute1);
      result.faces.push_back(face);
   }
   MFEM_VERIFY(!result.faces.empty(), "conformal observation surface is empty");
   return result;
}

real_t Flux(Mesh &mesh,
            const GridFunction &field,
            SurfaceAudit &surface,
            int quadrature_multiplier)
{
   Vector positive_normal(3);
   positive_normal = 0.0;
   positive_normal(surface.definition.normal_axis) = 1.0;
   real_t flux = 0.0;
   real_t area = 0.0;
   Vector field_value;
   for (const int face : surface.faces)
   {
      FaceElementTransformations *transformations =
         mesh.GetFaceElementTransformations(face);
      MFEM_VERIFY(transformations != nullptr && transformations->Elem2No >= 0,
                  "flux surface must be internal");
      const IntegrationRule &rule = IntRules.Get(
         transformations->FaceGeom,
         quadrature_multiplier *
            (2 * field.FESpace()->GetMaxElementOrder() + 2));
      for (int q = 0; q < rule.GetNPoints(); ++q)
      {
         const IntegrationPoint &face_ip = rule.IntPoint(q);
         transformations->SetAllIntPoints(&face_ip);
         Vector normal(3);
         CalcOrtho(transformations->Face->Jacobian(), normal);
         const real_t sign = normal * positive_normal >= 0.0 ? 1.0 : -1.0;
         field.GetVectorValue(transformations->Elem1No,
                              transformations->GetElement1IntPoint(),
                              field_value);
         flux += sign * (field_value * normal) * face_ip.weight;
         area += normal.Norml2() * face_ip.weight;
      }
   }
   surface.area = area;
   return flux;
}

Norms VolumeNorms(Mesh &mesh,
                  const GridFunction &field,
                  bool shell_only,
                  int quadrature_order)
{
   real_t local_error_squared = 0.0;
   real_t local_reference_squared = 0.0;
   real_t local_numeric_squared = 0.0;
   Vector position;
   Vector numeric;
   Vector exact;
   for (int element = 0; element < mesh.GetNE(); ++element)
   {
      ElementTransformation *transformation =
         mesh.GetElementTransformation(element);
      const Geometry::Type geometry = mesh.GetElementBaseGeometry(element);
      const IntegrationRule &rule = IntRules.Get(geometry, quadrature_order);
      for (int point = 0; point < rule.GetNPoints(); ++point)
      {
         const IntegrationPoint &ip = rule.IntPoint(point);
         transformation->SetIntPoint(&ip);
         transformation->Transform(ip, position);
         const real_t radius = std::hypot(position(0), position(1));
         if (shell_only && (radius < shell_min || radius > shell_max))
         {
            continue;
         }
         field.GetVectorValue(element, ip, numeric);
         ExactMagneticFluxDensity(position, exact);
         const real_t weight = ip.weight * transformation->Weight();
         Vector difference(numeric);
         difference -= exact;
         local_error_squared += weight * (difference * difference);
         local_reference_squared += weight * (exact * exact);
         local_numeric_squared += weight * (numeric * numeric);
      }
   }
   return {std::sqrt(local_error_squared),
           std::sqrt(local_reference_squared),
           std::sqrt(local_numeric_squared)};
}

void WriteRecovery(std::ostream &output, const RecoveryAudit &audit)
{
   output << "{\"system\":\"M_H H = F_H(mu^-1 B)\",\"iterations\":"
          << audit.iterations << ",\"iteration_limit\":"
          << recovery_iteration_limit << ",\"exhausted\":";
   WriteBool(output, audit.exhausted);
   output << ",\"reported_converged\":";
   WriteBool(output, audit.converged);
   output << ",\"relative_residual\":" << audit.relative_residual << '}';
}

void WriteSurface(std::ostream &output, const SurfaceAudit &surface)
{
   output << "{\"id\":\"" << surface.definition.id << "\",\"face_count\":"
          << surface.faces.size() << ",\"unique_face_count\":"
          << std::set<int>(surface.faces.begin(), surface.faces.end()).size()
          << ",\"all_faces_have_two_owners\":true,"
             "\"internal_faces_in_boundary\":false,\"owner_attributes\":[";
   int index = 0;
   for (const int attribute : surface.owner_attributes)
   {
      if (index++ > 0) { output << ','; }
      output << attribute;
   }
   output << "],\"orientation_dot_min\":"
          << surface.orientation_dot_min << ",\"area_m2\":"
          << surface.area << '}';
}

void WriteNorms(std::ostream &output, const Norms &norms)
{
   output << "{\"error_l2_t_sqrt_m3\":" << norms.error
          << ",\"reference_l2_t_sqrt_m3\":" << norms.reference
          << ",\"numeric_l2_t_sqrt_m3\":" << norms.numeric << '}';
}

} // namespace

int main(int argc, char *argv[])
{
   const char *mesh_path = "";
   const char *h_path = "";
   const char *b_path = "";
   const char *output_path = "";
   bool describe = false;
   OptionsParser options(argc, argv);
   options.AddOption(&describe,
                     "-d", "--describe",
                     "-no-d", "--no-describe",
                     "Describe capability only.",
                     "Run the read-only observation audit.");
   options.AddOption(&mesh_path, "-m", "--mesh", "Periodic MFEM mesh path.");
   options.AddOption(&h_path, "-h", "--h-grid-function", "H GridFunction.");
   options.AddOption(&b_path, "-b", "--b-grid-function", "B GridFunction.");
   options.AddOption(&output_path, "-o", "--output", "Native JSON output.");
   options.Parse();
   if (!options.Good())
   {
      options.PrintUsage(std::cerr);
      return 2;
   }
   if (describe)
   {
      std::cout << "{\"adapter_contract\":\"mfem-straight-conductor-v1-"
                   "read-only/v0\",\"mfem_version\":\""
                << MFEM_VERSION_STRING
                << "\",\"scalar\":\"float64\",\"solve_capability\":false,"
                   "\"mesh_generation_capability\":false,"
                   "\"rescaling_capability\":false}\n";
      return 0;
   }
   MFEM_VERIFY(std::filesystem::is_regular_file(mesh_path), "mesh is missing");
   MFEM_VERIFY(std::filesystem::is_regular_file(h_path), "H is missing");
   MFEM_VERIFY(std::filesystem::is_regular_file(b_path), "B is missing");
   MFEM_VERIFY(std::string(output_path).size() > 0, "output is required");

   std::ifstream mesh_input(mesh_path);
   MFEM_VERIFY(mesh_input.good(), "could not open mesh");
   Mesh mesh(mesh_input, 1, 1);
   MFEM_VERIFY(mesh.Dimension() == 3, "straight conductor mesh must be 3D");
   for (int element = 0; element < mesh.GetNE(); ++element)
   {
      MFEM_VERIFY(mesh.GetElementBaseGeometry(element) == Geometry::TETRAHEDRON,
                  "v1 observer requires tetrahedra");
   }
   GridFunction h = LoadGridFunction(mesh, h_path);
   GridFunction b = LoadGridFunction(mesh, b_path);
   const RecoveryAudit recovery = AuditHRecovery(mesh, h, b);
   GridFunction curl_h = DiscreteCurlH(h, b);

   const SurfaceDefinition definitions[] = {
      {"current-inner-profile", true, -0.12, 0.075, 0.0, 0.0, 0.0, 2},
      {"current-source-free-gap", true, -0.04, 0.15, 0.0, 0.0, 0.0, 2},
      {"current-return-profile", true, 0.04, 0.25, 0.0, 0.0, 0.0, 2},
      {"current-outside-return", true, 0.12, 0.35, 0.0, 0.0, 0.0, 2},
      {"b-flux-inner-profile", false, 0.0, 0.04, 0.08, -0.05, 0.05, 1},
      {"b-flux-source-free-gap", false, 0.0, 0.12, 0.18, -0.05, 0.05, 1},
      {"b-flux-return-profile", false, 0.0, 0.22, 0.28, -0.05, 0.05, 1},
      {"b-flux-outside-return", false, 0.0, 0.32, 0.38, -0.05, 0.05, 1}
   };
   std::vector<SurfaceAudit> surfaces;
   for (const auto &definition : definitions)
   {
      surfaces.push_back(FindSurface(mesh, definition));
   }
   real_t fluxes[8];
   real_t repeat_fluxes[8];
   for (int i = 0; i < 8; ++i)
   {
      const GridFunction &field = i < 4 ? curl_h : b;
      fluxes[i] = Flux(mesh, field, surfaces[i], 1);
      SurfaceAudit repeated = surfaces[i];
      repeat_fluxes[i] = Flux(mesh, field, repeated, 2);
   }
   const Norms full_norms = VolumeNorms(mesh, b, false, 8);
   const Norms shell_norms = VolumeNorms(mesh, b, true, 8);
   Vector zero(3);
   zero = 0.0;
   VectorConstantCoefficient zero_vector(zero);
   ConstantCoefficient zero_scalar(0.0);
   const real_t b_l2 = b.ComputeL2Error(zero_vector);
   const real_t div_b_l2 = b.ComputeDivError(&zero_scalar);
   const real_t div_b_relative =
      div_b_l2 * return_outer_radius /
      std::max(b_l2, std::numeric_limits<real_t>::min());

   std::ofstream output(output_path);
   MFEM_VERIFY(output.good(), "could not open native output");
   output << std::setprecision(17);
   output << "{\"schema_version\":\"mfem-straight-conductor-v1-native/v0\","
             "\"mesh\":{\"dimension\":3,\"element\":\"tetrahedron\","
             "\"elements\":" << mesh.GetNE()
          << ",\"boundary_elements\":" << mesh.GetNBE()
          << ",\"conformal_surfaces\":[";
   for (int i = 0; i < 8; ++i)
   {
      if (i > 0) { output << ','; }
      WriteSurface(output, surfaces[i]);
   }
   output << "]},\"h_recovery\":";
   WriteRecovery(output, recovery);
   output << ",\"div_b_relative_l2\":" << div_b_relative
          << ",\"current_disks\":[";
   for (int i = 0; i < 4; ++i)
   {
      if (i > 0) { output << ','; }
      output << "{\"id\":\"" << definitions[i].id << "\",\"flux_a\":"
             << fluxes[i] << ",\"repeat_flux_a\":" << repeat_fluxes[i]
             << ",\"rescaled\":false}";
   }
   output << "],\"b_flux_patches\":[";
   for (int i = 4; i < 8; ++i)
   {
      if (i > 4) { output << ','; }
      output << "{\"id\":\"" << definitions[i].id << "\",\"flux_wb\":"
             << fluxes[i] << ",\"repeat_flux_wb\":" << repeat_fluxes[i]
             << ",\"rescaled\":false}";
   }
   output << "],\"b_volume\":{\"full\":";
   WriteNorms(output, full_norms);
   output << ",\"shell\":";
   WriteNorms(output, shell_norms);
   output << "},\"operations\":{\"solve\":false,\"mesh_generation\":false,"
             "\"point_sampling\":false,\"line_sampling\":false,"
             "\"projection\":false,\"rescaling\":false}}\n";
   return 0;
}
