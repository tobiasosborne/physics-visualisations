// Thin MFEM 4.9 TeslaSolver adapter for the frozen periodic coaxial
// straight-conductor benchmark. MFEM owns the mesh topology, compatible
// finite-element spaces, source projection/cleaning, curl-curl solve, AMS
// preconditioning, and field recovery. This file adds only the analytic
// source callback and independently recomputable diagnostics.

#include "tesla_solver.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

using namespace mfem;
using namespace mfem::common;
using namespace mfem::electromagnetics;

namespace
{

real_t outer_half_width_m = 0.6;
real_t periodic_length_m = 0.4;
real_t inner_radius_m = 0.1;
real_t return_inner_radius_m = 0.2;
real_t return_outer_radius_m = 0.3;
real_t current_a = 1.0;
real_t shell_radial_min_m = 0.12;
real_t shell_radial_max_m = 0.18;

void CenterMesh(const Vector &x, Vector &y)
{
   y.SetSize(3);
   y(0) = x(0) - outer_half_width_m;
   y(1) = x(1) - outer_half_width_m;
   y(2) = x(2) - 0.5 * periodic_length_m;
}

real_t EnclosedCurrent(real_t radius)
{
   if (radius <= 0.0) { return 0.0; }
   if (radius < inner_radius_m)
   {
      const real_t u = radius * radius /
                       (inner_radius_m * inner_radius_m);
      return current_a * (1.0 - std::pow(1.0 - u, 3));
   }
   if (radius <= return_inner_radius_m) { return current_a; }
   if (radius < return_outer_radius_m)
   {
      const real_t denominator =
         return_outer_radius_m * return_outer_radius_m -
         return_inner_radius_m * return_inner_radius_m;
      const real_t u =
         (radius * radius -
          return_inner_radius_m * return_inner_radius_m) /
         denominator;
      return current_a * (1.0 - 3.0 * u * u + 2.0 * u * u * u);
   }
   return 0.0;
}

void CoaxialCurrent(const Vector &x, Vector &j)
{
   MFEM_VERIFY(x.Size() == 3,
               "periodic coaxial current requires three dimensions");
   j.SetSize(3);
   j = 0.0;
   const real_t radius = std::hypot(x(0), x(1));
   if (radius < inner_radius_m)
   {
      const real_t u = radius * radius /
                       (inner_radius_m * inner_radius_m);
      j(2) = 3.0 * current_a /
             (std::acos(-1.0) * inner_radius_m * inner_radius_m) *
             std::pow(1.0 - u, 2);
   }
   else if (radius > return_inner_radius_m &&
            radius < return_outer_radius_m)
   {
      const real_t denominator =
         return_outer_radius_m * return_outer_radius_m -
         return_inner_radius_m * return_inner_radius_m;
      const real_t u =
         (radius * radius -
          return_inner_radius_m * return_inner_radius_m) /
         denominator;
      j(2) = -6.0 * current_a /
             (std::acos(-1.0) * denominator) * u * (1.0 - u);
   }
}

void ExactMagneticFlux(const Vector &x, Vector &b)
{
   b.SetSize(3);
   b = 0.0;
   const real_t radius = std::hypot(x(0), x(1));
   if (radius <= std::numeric_limits<real_t>::epsilon()) { return; }
   const real_t magnitude =
      mu0_ * EnclosedCurrent(radius) /
      (2.0 * std::acos(-1.0) * radius);
   b(0) = -magnitude * x(1) / radius;
   b(1) = magnitude * x(0) / radius;
}

real_t GlobalNorm(const Vector &values, MPI_Comm comm)
{
   const real_t local = values * values;
   real_t global = 0.0;
   MPI_Allreduce(&local, &global, 1, MPITypeMap<real_t>::mpi_type,
                 MPI_SUM, comm);
   return std::sqrt(global);
}

real_t WeakDivergenceRelativeResidual(ParMesh &pmesh,
                                      const ParGridFunction &field,
                                      int order)
{
   H1_ParFESpace h1_space(&pmesh, order, pmesh.Dimension());
   ParMixedBilinearForm weak_div(field.ParFESpace(), &h1_space);
   auto *integrator = new VectorFEWeakDivergenceIntegrator;
   const Geometry::Type geometry = pmesh.GetTypicalElementGeometry();
   const int integration_order =
      pmesh.GetTypicalElementTransformation()->OrderW() + 2 * order;
   integrator->SetIntRule(&IntRules.Get(geometry, integration_order));
   weak_div.AddDomainIntegrator(integrator);
   weak_div.Assemble();
   weak_div.Finalize();
   ParGridFunction residual(&h1_space);
   weak_div.Mult(field, residual);
   Vector residual_true;
   Vector field_true;
   residual.GetTrueDofs(residual_true);
   field.GetTrueDofs(field_true);
   Array<int> essential_boundary(pmesh.bdr_attributes.Max());
   essential_boundary = 1;
   Array<int> essential_true_dofs;
   h1_space.GetEssentialTrueDofs(essential_boundary, essential_true_dofs);
   for (int i = 0; i < essential_true_dofs.Size(); ++i)
   {
      residual_true(essential_true_dofs[i]) = 0.0;
   }
   return GlobalNorm(residual_true, pmesh.GetComm()) /
          std::max(GlobalNorm(field_true, pmesh.GetComm()),
                   std::numeric_limits<real_t>::min());
}

real_t GradientTransposeRelative(ParMesh &pmesh,
                                 const ParGridFunction &field,
                                 int order)
{
   H1_ParFESpace h1_space(&pmesh, order, pmesh.Dimension());
   ParDiscreteGradOperator gradient(&h1_space, field.ParFESpace());
   gradient.Assemble();
   gradient.Finalize();
   ParGridFunction residual(&h1_space);
   gradient.MultTranspose(field, residual);
   Vector residual_true;
   Vector field_true;
   residual.GetTrueDofs(residual_true);
   field.GetTrueDofs(field_true);
   Array<int> essential_boundary(pmesh.bdr_attributes.Max());
   essential_boundary = 1;
   Array<int> essential_true_dofs;
   h1_space.GetEssentialTrueDofs(essential_boundary, essential_true_dofs);
   for (int i = 0; i < essential_true_dofs.Size(); ++i)
   {
      residual_true(essential_true_dofs[i]) = 0.0;
   }
   return GlobalNorm(residual_true, pmesh.GetComm()) /
          std::max(GlobalNorm(field_true, pmesh.GetComm()),
                   std::numeric_limits<real_t>::min());
}

struct CurrentIntegrals
{
   real_t inner = 0.0;
   real_t returning = 0.0;
   real_t net = 0.0;
};

CurrentIntegrals CallbackCrossSectionCurrent(int points_per_axis)
{
   CurrentIntegrals result;
   const real_t width = 2.0 * return_outer_radius_m;
   const real_t spacing = width / points_per_axis;
   Vector point(3);
   point = 0.0;
   Vector value;
   for (int iy = 0; iy < points_per_axis; ++iy)
   {
      point(1) = -return_outer_radius_m + (iy + 0.5) * spacing;
      for (int ix = 0; ix < points_per_axis; ++ix)
      {
         point(0) = -return_outer_radius_m + (ix + 0.5) * spacing;
         CoaxialCurrent(point, value);
         const real_t contribution = value(2) * spacing * spacing;
         const real_t radius = std::hypot(point(0), point(1));
         if (radius < inner_radius_m) { result.inner += contribution; }
         if (radius > return_inner_radius_m &&
             radius < return_outer_radius_m)
         {
            result.returning += contribution;
         }
         result.net += contribution;
      }
   }
   return result;
}

CurrentIntegrals FieldCrossSectionCurrent(ParMesh &pmesh,
                                          const ParGridFunction &field,
                                          int points_per_axis)
{
   const int point_count = points_per_axis * points_per_axis;
   DenseMatrix points(3, point_count);
   const real_t width = 2.0 * return_outer_radius_m;
   const real_t spacing = width / points_per_axis;
   int point_id = 0;
   for (int iy = 0; iy < points_per_axis; ++iy)
   {
      for (int ix = 0; ix < points_per_axis; ++ix)
      {
         points(0, point_id) =
            -return_outer_radius_m + (ix + 0.5) * spacing;
         points(1, point_id) =
            -return_outer_radius_m + (iy + 0.5) * spacing;
         points(2, point_id) = 0.0;
         ++point_id;
      }
   }
   Array<int> element_ids;
   Array<IntegrationPoint> integration_points;
   const int found = pmesh.FindPoints(
      points, element_ids, integration_points, false);
   MFEM_VERIFY(found == point_count,
               "not all current cross-section points were found");
   CurrentIntegrals result;
   Vector value;
   for (int point = 0; point < point_count; ++point)
   {
      field.GetVectorValue(element_ids[point], integration_points[point], value);
      const real_t contribution = value(2) * spacing * spacing;
      const real_t radius = std::hypot(points(0, point), points(1, point));
      if (radius < inner_radius_m) { result.inner += contribution; }
      if (radius > return_inner_radius_m &&
          radius < return_outer_radius_m)
      {
         result.returning += contribution;
      }
      result.net += contribution;
   }
   return result;
}

real_t AmpereCurrent(ParMesh &pmesh, const ParGridFunction &h,
                     real_t radius, real_t z, int points)
{
   DenseMatrix positions(3, points);
   const real_t dtheta = 2.0 * std::acos(-1.0) / points;
   for (int point = 0; point < points; ++point)
   {
      const real_t theta = (point + 0.5) * dtheta;
      positions(0, point) = radius * std::cos(theta);
      positions(1, point) = radius * std::sin(theta);
      positions(2, point) = z;
   }
   Array<int> element_ids;
   Array<IntegrationPoint> integration_points;
   const int found = pmesh.FindPoints(
      positions, element_ids, integration_points, false);
   MFEM_VERIFY(found == points, "not all Ampere-loop points were found");
   real_t circulation = 0.0;
   Vector value;
   for (int point = 0; point < points; ++point)
   {
      h.GetVectorValue(element_ids[point], integration_points[point], value);
      const real_t theta = (point + 0.5) * dtheta;
      circulation +=
         (-value(0) * std::sin(theta) + value(1) * std::cos(theta)) *
         radius * dtheta;
   }
   return circulation;
}

struct ShellNorms
{
   real_t error = 0.0;
   real_t reference = 0.0;
   real_t numeric = 0.0;
};

ShellNorms AnalyticShellNorms(ParMesh &pmesh,
                              const ParGridFunction &b,
                              int quadrature_order)
{
   real_t local_error_squared = 0.0;
   real_t local_reference_squared = 0.0;
   real_t local_numeric_squared = 0.0;
   Vector position;
   Vector numeric;
   Vector exact;
   for (int element = 0; element < pmesh.GetNE(); ++element)
   {
      ElementTransformation *transformation =
         pmesh.GetElementTransformation(element);
      const Geometry::Type geometry =
         pmesh.GetElementBaseGeometry(element);
      const IntegrationRule &rule =
         IntRules.Get(geometry, quadrature_order);
      for (int point = 0; point < rule.GetNPoints(); ++point)
      {
         const IntegrationPoint &ip = rule.IntPoint(point);
         transformation->SetIntPoint(&ip);
         transformation->Transform(ip, position);
         const real_t radius = std::hypot(position(0), position(1));
         if (radius < shell_radial_min_m ||
             radius > shell_radial_max_m)
         {
            continue;
         }
         b.GetVectorValue(element, ip, numeric);
         ExactMagneticFlux(position, exact);
         const real_t weight = ip.weight * transformation->Weight();
         Vector difference(numeric);
         difference -= exact;
         local_error_squared += weight * (difference * difference);
         local_reference_squared += weight * (exact * exact);
         local_numeric_squared += weight * (numeric * numeric);
      }
   }
   real_t local[3] = {
      local_error_squared, local_reference_squared, local_numeric_squared
   };
   real_t global[3] = {0.0, 0.0, 0.0};
   MPI_Allreduce(local, global, 3, MPITypeMap<real_t>::mpi_type,
                 MPI_SUM, pmesh.GetComm());
   return {std::sqrt(global[0]), std::sqrt(global[1]),
           std::sqrt(global[2])};
}

void WriteGridFunction(const std::filesystem::path &path,
                       const ParGridFunction &field)
{
   std::ofstream output(path);
   MFEM_VERIFY(output.good(), "could not open grid-function output");
   output << std::setprecision(17);
   field.SaveAsOne(output);
}

} // namespace

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();

   const char *output_directory = "/work/output";
   int order = 1;
   int cells_x = 24;
   int cells_y = 24;
   int cells_z = 8;
   int callback_quadrature_points = 384;
   int field_quadrature_points = 128;
   int ampere_points = 256;
   int shell_quadrature_order = 6;
   Vector ampere_loops;

   OptionsParser options(argc, argv);
   options.AddOption(&output_directory, "-o", "--output-directory",
                     "Existing output directory.");
   options.AddOption(&order, "-p", "--order", "TeslaSolver FE order.");
   options.AddOption(&outer_half_width_m, "-R", "--outer-half-width-m",
                     "Half-width of the square transverse domain in metres.");
   options.AddOption(&periodic_length_m, "-L", "--periodic-length-m",
                     "Topologically periodic axial-cell length in metres.");
   options.AddOption(&cells_x, "-nx", "--cells-x", "Cartesian x cells.");
   options.AddOption(&cells_y, "-ny", "--cells-y", "Cartesian y cells.");
   options.AddOption(&cells_z, "-nz", "--cells-z", "Cartesian z cells.");
   options.AddOption(&inner_radius_m, "-a", "--inner-radius-m",
                     "Inner conductor radius in metres.");
   options.AddOption(&return_inner_radius_m, "-b", "--return-inner-radius-m",
                     "Return conductor inner radius in metres.");
   options.AddOption(&return_outer_radius_m, "-c", "--return-outer-radius-m",
                     "Return conductor outer radius in metres.");
   options.AddOption(&current_a, "-I", "--current-a",
                     "Positive inner-conductor current in amperes.");
   options.AddOption(&shell_radial_min_m, "-sr0", "--shell-radial-min-m",
                     "Analytic comparison-shell minimum radius.");
   options.AddOption(&shell_radial_max_m, "-sr1", "--shell-radial-max-m",
                     "Analytic comparison-shell maximum radius.");
   options.AddOption(&callback_quadrature_points, "-cq",
                     "--callback-current-points",
                     "Midpoint points per axis for callback-current audit.");
   options.AddOption(&field_quadrature_points, "-fq",
                     "--field-current-points",
                     "Midpoint points per axis for FE-current audit.");
   options.AddOption(&ampere_points, "-aq", "--ampere-points",
                     "Midpoint points on each Ampere circle.");
   options.AddOption(&shell_quadrature_order, "-sq",
                     "--shell-quadrature-order",
                     "MFEM integration-rule order in the comparison shell.");
   options.AddOption(&ampere_loops, "-al", "--ampere-loops",
                     "Flat radius,z pairs for Ampere circles.");
   options.Parse();
   if (!options.Good())
   {
      if (Mpi::Root()) { options.PrintUsage(std::cerr); }
      return 2;
   }
   MFEM_VERIFY(Mpi::WorldSize() == 1,
               "the deterministic analytic adapter requires one MPI rank");
   MFEM_VERIFY(order >= 1 && cells_x >= 4 && cells_y >= 4 && cells_z >= 3,
               "FE order and Cartesian cell counts are too small");
   MFEM_VERIFY(0.0 < inner_radius_m &&
               inner_radius_m < return_inner_radius_m &&
               return_inner_radius_m < return_outer_radius_m &&
               return_outer_radius_m < outer_half_width_m,
               "coaxial and domain radii must be strictly ordered");
   MFEM_VERIFY(shell_radial_min_m > inner_radius_m &&
               shell_radial_max_m < return_inner_radius_m &&
               shell_radial_max_m > shell_radial_min_m,
               "comparison shell must lie strictly in the source-free gap");
   MFEM_VERIFY(periodic_length_m > 0.0,
               "periodic-cell length must be positive");
   MFEM_VERIFY(callback_quadrature_points >= 32 &&
               field_quadrature_points >= 32 && ampere_points >= 32 &&
               shell_quadrature_order >= 2,
               "diagnostic quadrature is below the frozen minimum");
   MFEM_VERIFY(ampere_loops.Size() >= 8 && ampere_loops.Size() % 2 == 0,
               "Ampere loops must contain at least four radius,z pairs");

   Mesh cartesian = Mesh::MakeCartesian3D(
      cells_x, cells_y, cells_z, Element::HEXAHEDRON,
      2.0 * outer_half_width_m, 2.0 * outer_half_width_m,
      periodic_length_m, false);
   cartesian.Transform(CenterMesh);
   Vector axial_translation(3);
   axial_translation = 0.0;
   axial_translation(2) = periodic_length_m;
   const std::vector<Vector> translations = {axial_translation};
   const std::vector<int> vertex_mapping =
      cartesian.CreatePeriodicVertexMapping(translations);
   Mesh periodic = Mesh::MakePeriodic(cartesian, vertex_mapping);
   // The identified z-min/z-max faces are now interior faces. Removing their
   // duplicate boundary elements prevents Tesla's outer tangential-A marker
   // from imposing a false axial end condition.
   periodic.RemoveInternalBoundaries();
   periodic.Finalize(true, true);
   ParMesh parallel_mesh(MPI_COMM_WORLD, periodic);
   parallel_mesh.Finalize(true);

   Array<int> current_boundaries;
   Array<int> voltage_boundaries;
   Vector voltage_values;
   ConstantCoefficient inverse_permeability(1.0 / mu0_);
   TeslaSolver solver(parallel_mesh, order, current_boundaries,
                      voltage_boundaries, voltage_values,
                      inverse_permeability, nullptr, CoaxialCurrent, nullptr);
   solver.UseRieszProjectedSourceRHS();
   solver.Update();
   solver.PrintSizes();
   solver.Assemble();
   solver.Solve();

   const ParGridFunction &a = solver.GetVectorPotential();
   const ParGridFunction &b = solver.GetMagneticFluxDensity();
   const ParGridFunction &h = solver.GetMagneticField();
   const ParGridFunction &j = solver.GetCurrentDensity();
   const ParGridFunction &j_raw = solver.GetRawCurrentDensity();
   const ParGridFunction &source_dual = solver.GetSourceDual();

   Vector zero_vector(3);
   zero_vector = 0.0;
   VectorConstantCoefficient zero_vector_coefficient(zero_vector);
   ConstantCoefficient zero_scalar_coefficient(0.0);
   const real_t a_l2 = a.ComputeL2Error(zero_vector_coefficient);
   const real_t b_l2 = b.ComputeL2Error(zero_vector_coefficient);
   const real_t j_l2 = j.ComputeL2Error(zero_vector_coefficient);
   const real_t div_b_l2 = b.ComputeDivError(&zero_scalar_coefficient);
   const real_t div_b_relative =
      div_b_l2 * return_outer_radius_m /
      std::max(b_l2, std::numeric_limits<real_t>::min());
   const real_t clean_weak_divergence =
      WeakDivergenceRelativeResidual(parallel_mesh, j, order);
   const real_t source_rhs_compatibility =
      GradientTransposeRelative(parallel_mesh, source_dual, order);
   const real_t gauge_orthogonality =
      GradientTransposeRelative(parallel_mesh, a, order);
   const CurrentIntegrals callback_current =
      CallbackCrossSectionCurrent(callback_quadrature_points);
   const CurrentIntegrals raw_current =
      FieldCrossSectionCurrent(parallel_mesh, j_raw,
                               field_quadrature_points);
   const CurrentIntegrals clean_current =
      FieldCrossSectionCurrent(parallel_mesh, j,
                               field_quadrature_points);
   const ShellNorms shell =
      AnalyticShellNorms(parallel_mesh, b, shell_quadrature_order);

   const std::filesystem::path output_path(output_directory);
   std::filesystem::create_directories(output_path);
   {
      std::ofstream mesh_output(output_path / "mesh.mesh");
      MFEM_VERIFY(mesh_output.good(), "could not open mesh output");
      mesh_output << std::setprecision(17);
      parallel_mesh.PrintAsOne(mesh_output);
   }
   WriteGridFunction(output_path / "A.gf", a);
   WriteGridFunction(output_path / "B.gf", b);
   WriteGridFunction(output_path / "H.gf", h);
   WriteGridFunction(output_path / "J.gf", j);
   WriteGridFunction(output_path / "J-raw.gf", j_raw);

   std::ofstream metrics(output_path / "metrics.json");
   MFEM_VERIFY(metrics.good(), "could not open metrics output");
   metrics << std::setprecision(17);
   metrics << "{\n";
   metrics << "\"schema_version\":\"mfem-straight-conductor-solver-metrics/v0\",\n";
   metrics << "\"configuration\":{";
   metrics << "\"outer_half_width_m\":" << outer_half_width_m << ',';
   metrics << "\"periodic_length_m\":" << periodic_length_m << ',';
   metrics << "\"cells_x\":" << cells_x << ',';
   metrics << "\"cells_y\":" << cells_y << ',';
   metrics << "\"cells_z\":" << cells_z << "},\n";
   metrics << "\"mesh\":{";
   metrics << "\"elements\":" << parallel_mesh.GetGlobalNE() << ',';
   metrics << "\"vertices\":" << parallel_mesh.GetNV() << ',';
   metrics << "\"boundary_elements\":" << parallel_mesh.GetNBE() << ',';
   metrics << "\"periodic_axis\":\"z\",";
   metrics << "\"periodic_faces_removed\":true,";
   metrics << "\"element\":\"hexahedron\"},\n";
   metrics << "\"spaces\":{";
   metrics << "\"A\":{\"family\":\"Nedelec H(curl)\",\"order\":"
           << order << ",\"global_true_dofs\":"
           << a.ParFESpace()->GlobalTrueVSize() << "},";
   metrics << "\"B\":{\"family\":\"Raviart-Thomas H(div)\",\"order\":"
           << order << ",\"global_true_dofs\":"
           << b.ParFESpace()->GlobalTrueVSize() << "},";
   metrics << "\"J\":{\"family\":\"Nedelec H(curl)\",\"order\":"
           << order << ",\"global_true_dofs\":"
           << j.ParFESpace()->GlobalTrueVSize() << "}},\n";
   metrics << "\"source\":{";
   metrics << "\"requested_current_a\":" << current_a << ',';
   metrics << "\"callback_inner_current_a\":" << callback_current.inner << ',';
   metrics << "\"callback_return_current_a\":" << callback_current.returning << ',';
   metrics << "\"callback_net_current_a\":" << callback_current.net << ',';
   metrics << "\"raw_inner_current_a\":" << raw_current.inner << ',';
   metrics << "\"raw_return_current_a\":" << raw_current.returning << ',';
   metrics << "\"raw_net_current_a\":" << raw_current.net << ',';
   metrics << "\"clean_inner_current_a\":" << clean_current.inner << ',';
   metrics << "\"clean_return_current_a\":" << clean_current.returning << ',';
   metrics << "\"clean_net_current_a\":" << clean_current.net << ',';
   metrics << "\"rhs_assembly\":\"callback H(curl) mass Riesz, upstream divergence cleaning, upstream mass dual\",";
   metrics << "\"riesz_mass_solve\":{";
   metrics << "\"enabled\":true,\"iterations\":"
           << solver.GetSourceRieszIterations() << ',';
   metrics << "\"final_relative_residual\":"
           << solver.GetSourceRieszFinalResidual() << ',';
   metrics << "\"relative_tolerance\":1e-12,\"maximum_iterations\":500}},\n";
   metrics << "\"norms\":{";
   metrics << "\"A_l2_t_m_sqrt_m3\":" << a_l2 << ',';
   metrics << "\"B_l2_t_sqrt_m3\":" << b_l2 << ',';
   metrics << "\"J_l2_a_per_m2_sqrt_m3\":" << j_l2 << ',';
   metrics << "\"source_rhs_gradient_compatibility_relative_algebraic\":"
           << source_rhs_compatibility << ',';
   metrics << "\"J_clean_weak_divergence_relative_algebraic\":"
           << clean_weak_divergence << ',';
   metrics << "\"div_B_l2_t_per_m_sqrt_m3\":" << div_b_l2 << ',';
   metrics << "\"div_B_relative_l2\":" << div_b_relative << ',';
   metrics << "\"gauge_gradient_orthogonality_relative_algebraic\":"
           << gauge_orthogonality << "},\n";
   metrics << "\"analytic_shell\":{";
   metrics << "\"radial_min_m\":" << shell_radial_min_m << ',';
   metrics << "\"radial_max_m\":" << shell_radial_max_m << ',';
   metrics << "\"error_l2_t_sqrt_m3\":" << shell.error << ',';
   metrics << "\"reference_l2_t_sqrt_m3\":" << shell.reference << ',';
   metrics << "\"numeric_l2_t_sqrt_m3\":" << shell.numeric << ',';
   metrics << "\"relative_l2_error\":"
           << shell.error /
                 std::max(shell.reference,
                          std::numeric_limits<real_t>::min()) << ',';
   metrics << "\"quadrature_order\":" << shell_quadrature_order << "},\n";
   metrics << "\"ampere_loops\":[";
   for (int loop = 0; loop < ampere_loops.Size() / 2; ++loop)
   {
      if (loop > 0) { metrics << ','; }
      const real_t radius = ampere_loops(2 * loop);
      const real_t z = ampere_loops(2 * loop + 1);
      metrics << "{\"radius_m\":" << radius << ",\"z_m\":" << z;
      metrics << ",\"observed_current_a\":"
              << AmpereCurrent(parallel_mesh, h, radius, z,
                               ampere_points);
      metrics << ",\"observed_current_2x_quadrature_a\":"
              << AmpereCurrent(parallel_mesh, h, radius, z,
                               2 * ampere_points) << '}';
   }
   metrics << "]\n}\n";
   return 0;
}
