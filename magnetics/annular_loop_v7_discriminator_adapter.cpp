// Read-only MFEM postprocessor for the annular-loop v7 D0/D1 discriminator.
//
// This adapter never assembles Tesla's curl-curl problem and never changes a
// GridFunction.  D0 reopens the rejected v6 mesh/H/B artifacts and records
// containing-element path semantics.  D1 evaluates only conformal internal
// face fluxes from a separately produced mesh/H/B artifact.  The one linear
// operation is an explicit replay/audit of the H mass-recovery system; it is
// not a magnetostatic solve and its residual is reported without rescaling.

// The source is intentionally separate from annular_loop_adapter.cpp so the
// rejected v6 producer and evidence remain immutable.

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
constexpr int recovery_iteration_limit = 500;
constexpr real_t recovery_tolerance = 1.0e-12;

struct RecoveryAudit
{
   int iterations;
   bool exhausted;
   bool converged;
   real_t relative_residual;
};

struct SampleOwnership
{
   int index;
   int element;
   real_t diameter;
};

struct PathEvaluation
{
   std::string id;
   std::string unit;
   real_t value;
   std::vector<SampleOwnership> ownership;
};

struct SurfaceAudit
{
   std::string id;
   std::string adjacent_region;
   std::vector<int> faces;
   real_t orientation_dot_min = 1.0;
   real_t area = 0.0;
};

real_t Relative(real_t value, real_t reference)
{
   return std::abs(value - reference) /
          std::max(std::abs(reference), std::numeric_limits<real_t>::min());
}

void WriteBool(std::ostream &output, bool value)
{
   output << (value ? "true" : "false");
}

void WriteVector(std::ostream &output, const Vector &value)
{
   output << '[';
   for (int i = 0; i < value.Size(); ++i)
   {
      if (i > 0) { output << ','; }
      output << value(i);
   }
   output << ']';
}

GridFunction LoadGridFunction(Mesh &mesh, const std::filesystem::path &path)
{
   std::ifstream input(path);
   MFEM_VERIFY(input.good(), "could not open GridFunction");
   return GridFunction(&mesh, input);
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
   ScalarVectorProductCoefficient h_rhs_coefficient(inverse_mu,
                                                     b_coefficient);
   LinearForm rhs(h_space);
   rhs.AddDomainIntegrator(new VectorFEDomainLFIntegrator(h_rhs_coefficient));
   rhs.Assemble();

   SparseMatrix &matrix = mass.SpMat();
   Vector stored_h(h.Size());
   stored_h = h;
   Vector residual(rhs.Size());
   matrix.Mult(stored_h, residual);
   residual -= rhs;
   const real_t rhs_norm = std::max(rhs.Norml2(),
                                    std::numeric_limits<real_t>::min());
   const real_t stored_relative_residual = residual.Norml2() / rhs_norm;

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

   return {
      pcg.GetNumIterations(),
      pcg.GetNumIterations() >= recovery_iteration_limit,
      pcg.GetConverged(),
      stored_relative_residual
   };
}

void LocatePoints(Mesh &mesh,
                  DenseMatrix &points,
                  Array<int> &element_ids,
                  Array<IntegrationPoint> &integration_points)
{
   const int found = mesh.FindPoints(points, element_ids,
                                     integration_points, false);
   MFEM_VERIFY(found == points.Width(), "not all diagnostic points were found");
   for (int i = 0; i < element_ids.Size(); ++i)
   {
      MFEM_VERIFY(element_ids[i] >= 0, "diagnostic point has no owner");
   }
}

PathEvaluation AxisSegment(Mesh &mesh,
                           const GridFunction &h,
                           const std::string &id,
                           real_t center_z,
                           int points,
                           real_t offset_x,
                           real_t offset_y)
{
   constexpr real_t length = 0.01;
   DenseMatrix positions(3, points);
   for (int i = 0; i < points; ++i)
   {
      positions(0, i) = offset_x;
      positions(1, i) = offset_y;
      positions(2, i) = center_z - 0.5 * length +
                         (i + 0.5) * length / points;
   }
   Array<int> element_ids;
   Array<IntegrationPoint> integration_points;
   LocatePoints(mesh, positions, element_ids, integration_points);
   real_t sum = 0.0;
   Vector value;
   std::vector<SampleOwnership> ownership;
   ownership.reserve(points);
   for (int i = 0; i < points; ++i)
   {
      h.GetVectorValue(element_ids[i], integration_points[i], value);
      sum += mu0 * value(2);
      ownership.push_back({i, element_ids[i],
                           mesh.GetElementSize(element_ids[i], 1)});
   }
   return {id, "T", sum / points, ownership};
}

PathEvaluation AmpereContour(Mesh &mesh,
                             const GridFunction &h,
                             int points_per_side,
                             real_t offset_x,
                             real_t offset_y)
{
   constexpr real_t x0 = 0.15;
   constexpr real_t x1 = 0.35;
   constexpr real_t z0 = -0.1;
   constexpr real_t z1 = 0.1;
   const int points = 4 * points_per_side;
   DenseMatrix positions(3, points);
   DenseMatrix tangents(3, points);
   int point = 0;
   auto add_side = [&](real_t start_x, real_t start_z,
                       real_t delta_x, real_t delta_z)
   {
      for (int i = 0; i < points_per_side; ++i)
      {
         const real_t t = (i + 0.5) / points_per_side;
         positions(0, point) = start_x + t * delta_x + offset_x;
         positions(1, point) = offset_y;
         positions(2, point) = start_z + t * delta_z;
         tangents(0, point) = delta_x / points_per_side;
         tangents(1, point) = 0.0;
         tangents(2, point) = delta_z / points_per_side;
         ++point;
      }
   };
   // Counter-clockwise when viewed from +y; positive enclosed J_phi is +y.
   add_side(x0, z0, x1 - x0, 0.0);
   add_side(x1, z0, 0.0, z1 - z0);
   add_side(x1, z1, x0 - x1, 0.0);
   add_side(x0, z1, 0.0, z0 - z1);

   Array<int> element_ids;
   Array<IntegrationPoint> integration_points;
   LocatePoints(mesh, positions, element_ids, integration_points);
   real_t integral = 0.0;
   Vector value;
   std::vector<SampleOwnership> ownership;
   ownership.reserve(points);
   for (int i = 0; i < points; ++i)
   {
      h.GetVectorValue(element_ids[i], integration_points[i], value);
      integral += value(0) * tangents(0, i) + value(2) * tangents(2, i);
      ownership.push_back({i, element_ids[i],
                           mesh.GetElementSize(element_ids[i], 1)});
   }
   return {"ampere-xz", "A", integral, ownership};
}

void WriteRecovery(std::ostream &output, const RecoveryAudit &audit)
{
   output << "{\"system\":\"M_H H = F_H(mu^-1 B)\",";
   output << "\"iterations\":" << audit.iterations << ',';
   output << "\"iteration_limit\":" << recovery_iteration_limit << ',';
   output << "\"exhausted\":";
   WriteBool(output, audit.exhausted);
   output << ",\"reported_converged\":";
   WriteBool(output, audit.converged);
   output << ",\"relative_residual\":" << audit.relative_residual << '}';
}

void WriteOwnership(std::ostream &output,
                    const std::vector<SampleOwnership> &ownership)
{
   output << '[';
   for (std::size_t i = 0; i < ownership.size(); ++i)
   {
      if (i > 0) { output << ','; }
      output << "{\"sample_index\":" << ownership[i].index;
      output << ",\"containing_element_id\":" << ownership[i].element;
      output << ",\"containing_element_diameter_m\":"
             << ownership[i].diameter << '}';
   }
   output << ']';
}

int UniqueElements(const std::vector<SampleOwnership> &ownership)
{
   std::set<int> unique;
   for (const auto &sample : ownership) { unique.insert(sample.element); }
   return static_cast<int>(unique.size());
}

void WriteD0Path(std::ostream &output,
                 Mesh &mesh,
                 const GridFunction &h,
                 const PathEvaluation &nominal,
                 real_t center_z,
                 bool ampere,
                 int sample_count)
{
   output << "{\"path_id\":\"" << nominal.id << "\",\"unit\":\""
          << nominal.unit << "\",\"functional_value_si\":" << nominal.value;
   output << ",\"samples\":";
   WriteOwnership(output, nominal.ownership);
   output << ",\"unique_element_count\":"
          << UniqueElements(nominal.ownership);
   output << ",\"offset_sensitivity\":[";
   const real_t offsets[] = {1.0e-8, 1.0e-6, 1.0e-4};
   const char *directions[] = {"+x", "-x", "+y", "-y"};
   int written = 0;
   for (const real_t offset : offsets)
   {
      for (int direction = 0; direction < 4; ++direction)
      {
         const real_t dx = direction == 0 ? offset :
                           direction == 1 ? -offset : 0.0;
         const real_t dy = direction == 2 ? offset :
                           direction == 3 ? -offset : 0.0;
         const PathEvaluation shifted = ampere
            ? AmpereContour(mesh, h, sample_count, dx, dy)
            : AxisSegment(mesh, h, nominal.id, center_z, sample_count, dx, dy);
         if (written++ > 0) { output << ','; }
         output << "{\"offset_m\":" << offset << ",\"direction\":\""
                << directions[direction] << "\",\"functional_value_si\":"
                << shifted.value << ",\"relative_change\":"
                << Relative(shifted.value, nominal.value) << '}';
      }
   }
   output << "]}";
}

void RunD0(const std::filesystem::path &mesh_path,
           const std::filesystem::path &h_path,
           const std::filesystem::path &b_path,
           const std::filesystem::path &output_path,
           const std::string &artifact_id)
{
   std::ifstream mesh_input(mesh_path);
   MFEM_VERIFY(mesh_input.good(), "could not open mesh");
   Mesh mesh(mesh_input, 1, 1);
   GridFunction h = LoadGridFunction(mesh, h_path);
   GridFunction b = LoadGridFunction(mesh, b_path);
   MFEM_VERIFY(h.VectorDim() == 3 && b.VectorDim() == 3,
               "H and B must be three-component fields");

   const RecoveryAudit recovery = AuditHRecovery(mesh, h, b);
   constexpr int axis_points = 128;
   constexpr int ampere_points = 128;
   const PathEvaluation axis0 = AxisSegment(mesh, h, "axis-z-0", 0.0,
                                            axis_points, 0.0, 0.0);
   const PathEvaluation axis1 = AxisSegment(mesh, h, "axis-z-0p1", 0.1,
                                            axis_points, 0.0, 0.0);
   const PathEvaluation axis2 = AxisSegment(mesh, h, "axis-z-0p2", 0.2,
                                            axis_points, 0.0, 0.0);
   const PathEvaluation ampere = AmpereContour(mesh, h, ampere_points,
                                                0.0, 0.0);

   std::ofstream output(output_path);
   MFEM_VERIFY(output.good(), "could not open D0 output");
   output << std::setprecision(17);
   output << "{\"schema_version\":\"mfem-annular-v7-native/v0\",";
   output << "\"mode\":\"d0-read-only\",\"artifact_id\":\""
          << artifact_id << "\",\"path_diagnostics\":[";
   WriteD0Path(output, mesh, h, axis0, 0.0, false, axis_points);
   output << ',';
   WriteD0Path(output, mesh, h, axis1, 0.1, false, axis_points);
   output << ',';
   WriteD0Path(output, mesh, h, axis2, 0.2, false, axis_points);
   output << ',';
   WriteD0Path(output, mesh, h, ampere, 0.0, true, ampere_points);
   output << "],\"h_recovery\":";
   WriteRecovery(output, recovery);
   output << ",\"operations\":{\"solve\":false,\"mesh_generation\":false,"
             "\"projection\":false,\"rescaling\":false}}\n";
}

bool VertexOnSurface(const Vector &vertex,
                     const std::string &surface_id,
                     real_t tolerance)
{
   if (surface_id == "source-cross-section")
   {
      return std::abs(vertex(1)) <= tolerance &&
             vertex(0) >= 0.2 - tolerance && vertex(0) <= 0.3 + tolerance &&
             vertex(2) >= -0.05 - tolerance && vertex(2) <= 0.05 + tolerance;
   }
   real_t z = 0.0;
   if (surface_id == "disk-axis-z-0p1") { z = 0.1; }
   if (surface_id == "disk-axis-z-0p2") { z = 0.2; }
   return std::abs(vertex(2) - z) <= tolerance &&
          vertex(0) * vertex(0) + vertex(1) * vertex(1) <=
             0.01 * 0.01 + tolerance;
}

SurfaceAudit FindSurface(Mesh &mesh,
                         const std::string &id,
                         const std::string &adjacent_region)
{
   constexpr real_t coordinate_tolerance = 1.0e-13;
   SurfaceAudit result;
   result.id = id;
   result.adjacent_region = adjacent_region;
   Vector positive_normal(3);
   positive_normal = 0.0;
   positive_normal(id == "source-cross-section" ? 1 : 2) = 1.0;

   for (int face = 0; face < mesh.GetNumFaces(); ++face)
   {
      Array<int> vertices;
      mesh.GetFaceVertices(face, vertices);
      bool on_surface = vertices.Size() >= 3;
      for (int i = 0; i < vertices.Size() && on_surface; ++i)
      {
         Vector vertex(mesh.GetVertex(vertices[i]), 3);
         on_surface = VertexOnSurface(vertex, id, coordinate_tolerance);
      }
      if (!on_surface) { continue; }

      int element1 = -1;
      int element2 = -1;
      mesh.GetFaceElements(face, &element1, &element2);
      MFEM_VERIFY(element1 >= 0 && element2 >= 0,
                  "conformal discriminator surface is an MFEM boundary");
      const int attribute1 = mesh.GetAttribute(element1);
      const int attribute2 = mesh.GetAttribute(element2);
      if (id == "source-cross-section")
      {
         MFEM_VERIFY(attribute1 == attribute2 && attribute1 != 1,
                     "source cross-section owners must both be source");
      }
      else
      {
         MFEM_VERIFY(attribute1 == attribute2 && attribute1 == 1,
                     "observation-disk owners must both be air");
      }

      FaceElementTransformations *transformations =
         mesh.GetFaceElementTransformations(face);
      MFEM_VERIFY(transformations != nullptr,
                  "conformal face lacks transformations");
      const IntegrationPoint &centre =
         Geometries.GetCenter(transformations->FaceGeom);
      transformations->Face->SetIntPoint(&centre);
      Vector normal(3);
      CalcOrtho(transformations->Face->Jacobian(), normal);
      const real_t norm = normal.Norml2();
      MFEM_VERIFY(norm > 0.0, "conformal face has zero normal");
      const real_t orientation = std::abs(normal * positive_normal) / norm;
      result.orientation_dot_min =
         std::min(result.orientation_dot_min, orientation);
      result.faces.push_back(face);
   }
   MFEM_VERIFY(!result.faces.empty(), "conformal surface has no mesh faces");
   return result;
}

real_t Flux(Mesh &mesh,
            const GridFunction &field,
            SurfaceAudit &surface,
            int quadrature_multiplier = 1)
{
   Vector positive_normal(3);
   positive_normal = 0.0;
   positive_normal(surface.id == "source-cross-section" ? 1 : 2) = 1.0;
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

void WriteSurface(std::ostream &output, const SurfaceAudit &surface)
{
   output << "{\"id\":\"" << surface.id << "\",\"face_count\":"
          << surface.faces.size() << ",\"unique_face_count\":"
          << std::set<int>(surface.faces.begin(), surface.faces.end()).size();
   output << ",\"all_faces_have_two_owners\":true,";
   output << "\"internal_faces_in_boundary\":false,\"adjacent_region\":\""
          << surface.adjacent_region << "\",\"orientation_dot_min\":"
          << surface.orientation_dot_min << '}';
}

void RunD1(const std::filesystem::path &mesh_path,
           const std::filesystem::path &h_path,
           const std::filesystem::path &b_path,
           const std::filesystem::path &output_path)
{
   std::ifstream mesh_input(mesh_path);
   MFEM_VERIFY(mesh_input.good(), "could not open mesh");
   Mesh mesh(mesh_input, 1, 1);
   GridFunction h = LoadGridFunction(mesh, h_path);
   GridFunction b = LoadGridFunction(mesh, b_path);
   const RecoveryAudit recovery = AuditHRecovery(mesh, h, b);
   GridFunction curl_h = DiscreteCurlH(h, b);

   SurfaceAudit source = FindSurface(mesh, "source-cross-section",
                                     "source-on-both-sides");
   SurfaceAudit disk0 = FindSurface(mesh, "disk-axis-z-0",
                                    "air-on-both-sides");
   SurfaceAudit disk1 = FindSurface(mesh, "disk-axis-z-0p1",
                                    "air-on-both-sides");
   SurfaceAudit disk2 = FindSurface(mesh, "disk-axis-z-0p2",
                                    "air-on-both-sides");
   const real_t source_flux = Flux(mesh, curl_h, source);
   SurfaceAudit source_repeat = source;
   const real_t source_flux_repeat = Flux(mesh, curl_h, source_repeat, 2);
   const real_t disk_flux0 = Flux(mesh, b, disk0);
   const real_t disk_flux1 = Flux(mesh, b, disk1);
   const real_t disk_flux2 = Flux(mesh, b, disk2);

   std::ofstream output(output_path);
   MFEM_VERIFY(output.good(), "could not open D1 output");
   output << std::setprecision(17);
   output << "{\"schema_version\":\"mfem-annular-v7-native/v0\",";
   output << "\"mode\":\"d1-conformal-flux\",\"mesh\":{\"tetrahedra\":"
          << mesh.GetNE() << ",\"conformal_surfaces\":[";
   WriteSurface(output, source);
   output << ',';
   WriteSurface(output, disk0);
   output << ',';
   WriteSurface(output, disk1);
   output << ',';
   WriteSurface(output, disk2);
   output << "]},\"h_recovery\":";
   WriteRecovery(output, recovery);
   output << ",\"source_section\":{\"flux_a\":" << source_flux
          << ",\"flux_unit\":\"A\""
          << ",\"quadrature_repeat_flux_a\":" << source_flux_repeat
          << ",\"quadrature_repeat_relative_change\":"
          << Relative(source_flux_repeat, source_flux)
          << ",\"face_area_m2\":" << source.area
          << ",\"area_unit\":\"m^2\""
          << ",\"rescaled\":false},\"observation_disks\":[";
   const SurfaceAudit disks[] = {disk0, disk1, disk2};
   const real_t fluxes[] = {disk_flux0, disk_flux1, disk_flux2};
   for (int i = 0; i < 3; ++i)
   {
      if (i > 0) { output << ','; }
      output << "{\"id\":\"" << disks[i].id << "\",\"flux_wb\":"
             << fluxes[i] << ",\"flux_unit\":\"Wb\",\"face_area_m2\":"
             << disks[i].area << ",\"area_unit\":\"m^2\""
             << ",\"average_bz_t\":" << fluxes[i] / disks[i].area
             << ",\"average_unit\":\"T\""
             << ",\"rescaled\":false}";
   }
   output << "],\"operations\":{\"solve\":false,\"mesh_generation\":false,"
             "\"projection\":false,\"rescaling\":false}}\n";
}

} // namespace

int main(int argc, char *argv[])
{
   const char *mode = "describe";
   const char *mesh_path = "";
   const char *h_path = "";
   const char *b_path = "";
   const char *output_path = "";
   const char *artifact_id = "fine";
   OptionsParser options(argc, argv);
   options.AddOption(&mode, "-mode", "--mode", "describe, d0, or d1");
   options.AddOption(&mesh_path, "-m", "--mesh", "MFEM mesh path");
   options.AddOption(&h_path, "-h", "--h-grid-function", "MFEM H GridFunction");
   options.AddOption(&b_path, "-b", "--b-grid-function", "MFEM B GridFunction");
   options.AddOption(&output_path, "-o", "--output", "Native JSON output path");
   options.AddOption(&artifact_id, "-id", "--artifact-id", "fine or air-large");
   options.Parse();
   if (!options.Good())
   {
      options.PrintUsage(std::cerr);
      return 2;
   }
   const std::string selected_mode(mode);
   if (selected_mode == "describe")
   {
      std::cout << "{\"adapter_contract\":\"mfem-annular-v7-read-only/v0\",";
      std::cout << "\"mfem_version\":\"" << MFEM_VERSION_STRING << "\",";
      std::cout << "\"scalar\":\"float64\",\"solve_capability\":false,";
      std::cout << "\"mesh_generation_capability\":false,";
      std::cout << "\"rescaling_capability\":false}\n";
      return 0;
   }
   MFEM_VERIFY(std::filesystem::is_regular_file(mesh_path), "mesh is missing");
   MFEM_VERIFY(std::filesystem::is_regular_file(h_path), "H is missing");
   MFEM_VERIFY(std::filesystem::is_regular_file(b_path), "B is missing");
   MFEM_VERIFY(std::string(output_path).size() > 0, "output path is required");
   if (selected_mode == "d0")
   {
      const std::string id(artifact_id);
      MFEM_VERIFY(id == "fine" || id == "air-large",
                  "D0 artifact id must be fine or air-large");
      RunD0(mesh_path, h_path, b_path, output_path, id);
      return 0;
   }
   if (selected_mode == "d1")
   {
      RunD1(mesh_path, h_path, b_path, output_path);
      return 0;
   }
   MFEM_ABORT("mode must be describe, d0, or d1");
   return 2;
}
