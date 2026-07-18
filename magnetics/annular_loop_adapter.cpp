// Thin adapter around MFEM 4.9 TeslaSolver for the frozen annular-loop case.
// MFEM owns the compatible FE spaces, divergence cleaning, curl-curl system,
// boundary treatment, Hypre AMS preconditioner, and all linear solves.

#include "tesla_solver.hpp"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

using namespace mfem;
using namespace mfem::common;
using namespace mfem::electromagnetics;

namespace
{

real_t inner_radius_m = 0.2;
real_t outer_radius_m = 0.3;
real_t axial_min_m = -0.05;
real_t axial_max_m = 0.05;
real_t current_a = 1.0;
real_t air_radius_m = 1.2;
real_t compact_normalization_coefficient = 36.0;
bool smooth_compact_source = false;

void ScaleToAirRadius(const Vector &x, Vector &y)
{
   y = x;
   y *= air_radius_m;
}

void AnnularCurrent(const Vector &x, Vector &j)
{
   MFEM_VERIFY(x.Size() == 3, "annular current requires three dimensions");
   j.SetSize(3);
   j = 0.0;
   const real_t radius = std::hypot(x(0), x(1));
   if (radius < inner_radius_m || radius > outer_radius_m ||
       x(2) < axial_min_m || x(2) > axial_max_m)
   {
      return;
   }
   MFEM_VERIFY(radius > 0.0, "positive inner radius must exclude the axis");
   const real_t radial_width = outer_radius_m - inner_radius_m;
   const real_t axial_width = axial_max_m - axial_min_m;
   real_t magnitude = current_a / (radial_width * axial_width);
   if (smooth_compact_source)
   {
      const real_t scale = compact_normalization_coefficient * current_a /
                           (std::pow(radial_width, 3) *
                            std::pow(axial_width, 3));
      magnitude = scale * (radius - inner_radius_m) *
                  (outer_radius_m - radius) * (x(2) - axial_min_m) *
                  (axial_max_m - x(2));
   }
   j(0) = -magnitude * x(1) / radius;
   j(1) = magnitude * x(0) / radius;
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
   const int integration_order =
      pmesh.GetTypicalElementTransformation()->OrderW() + 2 * order;
   const Geometry::Type geometry = pmesh.GetTypicalElementGeometry();
   auto *integrator = new VectorFEWeakDivergenceIntegrator;
   integrator->SetIntRule(&IntRules.Get(geometry, integration_order));
   weak_div.AddDomainIntegrator(integrator);
   weak_div.Assemble();
   weak_div.Finalize();
   ParGridFunction weak_residual(&h1_space);
   weak_div.Mult(field, weak_residual);
   Vector weak_residual_true;
   Vector field_true;
   weak_residual.GetTrueDofs(weak_residual_true);
   field.GetTrueDofs(field_true);
   Array<int> essential_boundary(pmesh.bdr_attributes.Max());
   essential_boundary = 1;
   Array<int> essential_true_dofs;
   h1_space.GetEssentialTrueDofs(essential_boundary, essential_true_dofs);
   for (int i = 0; i < essential_true_dofs.Size(); ++i)
   {
      weak_residual_true(essential_true_dofs[i]) = 0.0;
   }
   const real_t field_norm = GlobalNorm(field_true, pmesh.GetComm());
   return GlobalNorm(weak_residual_true, pmesh.GetComm()) /
          std::max(field_norm, std::numeric_limits<real_t>::min());
}

Vector Evaluate(const ParMesh &pmesh, const ParGridFunction &field,
                const Vector &point)
{
   DenseMatrix point_matrix(const_cast<real_t *>(point.GetData()), 3, 1);
   Array<int> element_ids;
   Array<IntegrationPoint> integration_points;
   const int found = const_cast<ParMesh &>(pmesh).FindPoints(
      point_matrix, element_ids, integration_points, false);
   MFEM_VERIFY(found == 1 && element_ids.Size() == 1 && element_ids[0] >= 0,
               "probe point was not found in the air mesh");
   Vector value;
   field.GetVectorValue(element_ids[0], integration_points[0], value);
   return value;
}

real_t AmpereContourCurrent(const ParMesh &pmesh,
                            const ParGridFunction &magnetic_field,
                            const Vector &contour_xz, int points_per_side)
{
   MFEM_VERIFY(contour_xz.Size() == 4,
               "Ampere contour requires x_min x_max z_min z_max");
   MFEM_VERIFY(contour_xz(0) > 0.0 && contour_xz(1) > contour_xz(0) &&
               contour_xz(3) > contour_xz(2),
               "Ampere contour bounds must be positive and ordered");
   real_t line_integral_b = 0.0;
   auto integrate_segment = [&](real_t x0, real_t z0,
                                real_t x1, real_t z1)
   {
      const real_t dx = (x1 - x0) / points_per_side;
      const real_t dz = (z1 - z0) / points_per_side;
      for (int point_id = 0; point_id < points_per_side; ++point_id)
      {
         Vector point(3);
         point = 0.0;
         point(0) = x0 + (point_id + 0.5) * dx;
         point(2) = z0 + (point_id + 0.5) * dz;
         const Vector h = Evaluate(pmesh, magnetic_field, point);
         line_integral_b += h(0) * dx + h(2) * dz;
      }
   };
   // Clockwise in the x-z coordinate plot corresponds to a +y (= +phi at
   // x>0) surface normal, matching the positive source-current convention.
   integrate_segment(contour_xz(0), contour_xz(2),
                     contour_xz(0), contour_xz(3));
   integrate_segment(contour_xz(0), contour_xz(3),
                     contour_xz(1), contour_xz(3));
   integrate_segment(contour_xz(1), contour_xz(3),
                     contour_xz(1), contour_xz(2));
   integrate_segment(contour_xz(1), contour_xz(2),
                     contour_xz(0), contour_xz(2));
   return line_integral_b;
}

real_t AxialSegmentAverageBz(const ParMesh &pmesh,
                             const ParGridFunction &magnetic_field,
                             const Vector &center, real_t segment_length,
                             int points)
{
   MFEM_VERIFY(segment_length > 0.0 && points >= 8,
               "axial segment average requires positive length and points");
   const real_t dz = segment_length / points;
   real_t integral_hz = 0.0;
   for (int point_id = 0; point_id < points; ++point_id)
   {
      Vector point(center);
      point(2) += -0.5 * segment_length + (point_id + 0.5) * dz;
      const Vector h = Evaluate(pmesh, magnetic_field, point);
      integral_hz += h(2) * dz;
   }
   return mu0_ * integral_hz / segment_length;
}

real_t SourceRHSCompatibility(ParMesh &pmesh,
                              const ParGridFunction &source_dual, int order)
{
   H1_ParFESpace h1_space(&pmesh, order, pmesh.Dimension());
   ParDiscreteGradOperator gradient(&h1_space, source_dual.ParFESpace());
   gradient.Assemble();
   gradient.Finalize();
   ParGridFunction compatibility(&h1_space);
   gradient.MultTranspose(source_dual, compatibility);
   Vector compatibility_true;
   Vector source_true;
   compatibility.GetTrueDofs(compatibility_true);
   source_dual.GetTrueDofs(source_true);
   Array<int> essential_boundary(pmesh.bdr_attributes.Max());
   essential_boundary = 1;
   Array<int> essential_true_dofs;
   h1_space.GetEssentialTrueDofs(essential_boundary, essential_true_dofs);
   for (int i = 0; i < essential_true_dofs.Size(); ++i)
   {
      compatibility_true(essential_true_dofs[i]) = 0.0;
   }
   return GlobalNorm(compatibility_true, pmesh.GetComm()) /
          std::max(GlobalNorm(source_true, pmesh.GetComm()),
                   std::numeric_limits<real_t>::min());
}

real_t CrossSectionCurrent(ParMesh &pmesh, const ParGridFunction &field,
                           int quadrature_points)
{
   const int point_count = quadrature_points * quadrature_points;
   DenseMatrix points(3, point_count);
   const real_t dr =
      (outer_radius_m - inner_radius_m) / quadrature_points;
   const real_t dz = (axial_max_m - axial_min_m) / quadrature_points;
   int point = 0;
   for (int iz = 0; iz < quadrature_points; ++iz)
   {
      for (int ir = 0; ir < quadrature_points; ++ir)
      {
         points(0, point) = inner_radius_m + (ir + 0.5) * dr;
         points(1, point) = 0.0;
         points(2, point) = axial_min_m + (iz + 0.5) * dz;
         ++point;
      }
   }
   Array<int> element_ids;
   Array<IntegrationPoint> integration_points;
   const int found = pmesh.FindPoints(
      points, element_ids, integration_points, false);
   MFEM_VERIFY(found == point_count,
               "not all current cross-section points were found");
   real_t integral = 0.0;
   Vector value;
   for (int i = 0; i < point_count; ++i)
   {
      field.GetVectorValue(element_ids[i], integration_points[i], value);
      integral += value(1) * dr * dz;
   }
   return integral;
}

void WriteGridFunction(const std::filesystem::path &path,
                       const ParGridFunction &field)
{
   std::ofstream output(path);
   MFEM_VERIFY(output.good(), "could not open grid-function output");
   output << std::setprecision(17);
   field.SaveAsOne(output);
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

} // namespace

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();

   const char *mesh_path =
      "/opt/mfem-v4.9/share/mfem/data/ball-nurbs.mesh";
   const char *output_directory = "/work/output";
   int order = 1;
   int uniform_refinements = 0;
   int cross_section_points = 48;
   int ampere_points_per_side = 128;
   int axial_segment_points = 128;
   real_t axial_segment_length_m = 0.01;
   bool mesh_is_si = false;
   bool direct_source_rhs = false;
   bool riesz_projected_source_rhs = false;
   Vector probe_points;
   Vector ampere_contour_xz(4);
   ampere_contour_xz(0) = 0.15;
   ampere_contour_xz(1) = 0.35;
   ampere_contour_xz(2) = -0.1;
   ampere_contour_xz(3) = 0.1;

   OptionsParser options(argc, argv);
   options.AddOption(&mesh_path, "-m", "--mesh", "Unit air-sphere mesh.");
   options.AddOption(&mesh_is_si,
                     "-si", "--mesh-is-si",
                     "-unit", "--mesh-is-unit",
                     "Read mesh coordinates as metres.",
                     "Scale a unit-sphere mesh by --air-radius-m.");
   options.AddOption(&output_directory, "-o", "--output-directory",
                     "Existing output directory.");
   options.AddOption(&order, "-p", "--order", "TeslaSolver FE order.");
   options.AddOption(&uniform_refinements, "-r", "--uniform-refinements",
                     "Uniform refinements after NURBS conversion.");
   options.AddOption(&air_radius_m, "-R", "--air-radius-m",
                     "Spherical air radius in metres.");
   options.AddOption(&inner_radius_m, "-ri", "--inner-radius-m",
                     "Annular source inner radius in metres.");
   options.AddOption(&outer_radius_m, "-ro", "--outer-radius-m",
                     "Annular source outer radius in metres.");
   options.AddOption(&axial_min_m, "-z0", "--axial-min-m",
                     "Annular source minimum z in metres.");
   options.AddOption(&axial_max_m, "-z1", "--axial-max-m",
                     "Annular source maximum z in metres.");
   options.AddOption(&current_a, "-I", "--current-a",
                     "Integrated source current in amperes.");
   options.AddOption(&smooth_compact_source,
                     "-smooth", "--smooth-compact-source",
                     "-uniform", "--uniform-source",
                     "Use C(r-ri)(ro-r)(z-z0)(z1-z) e_phi.",
                     "Use uniform J_phi on the rectangular cross-section.");
   options.AddOption(&compact_normalization_coefficient,
                     "-cn", "--compact-normalization-coefficient",
                     "Dimensionless coefficient C*dr^3*dz^3/I.");
   options.AddOption(&direct_source_rhs,
                     "-direct-j", "--direct-source-rhs",
                     "-projected-j", "--projected-source-rhs",
                     "Assemble integral W_i.J directly from the callback.",
                     "Use upstream Tesla H(curl) projection and cleaning.");
   options.AddOption(&riesz_projected_source_rhs,
                     "-riesz-j", "--riesz-projected-source-rhs",
                     "-no-riesz-j", "--no-riesz-projected-source-rhs",
                     "Use the callback mass Riesz representative, then the "
                     "upstream divergence-free projector and source dual.",
                     "Do not use the callback mass Riesz source path.");
   options.AddOption(&cross_section_points, "-q", "--cross-section-points",
                     "Midpoint samples per cross-section axis.");
   options.AddOption(&ampere_contour_xz, "-ac", "--ampere-contour-xz",
                     "Ampere contour x_min x_max z_min z_max in metres.");
   options.AddOption(&ampere_points_per_side, "-aq", "--ampere-points-per-side",
                     "Midpoint samples on each Ampere contour side.");
   options.AddOption(&axial_segment_length_m,
                     "-asl", "--axial-segment-length-m",
                     "Length of association-correct axial H line averages.");
   options.AddOption(&axial_segment_points,
                     "-asq", "--axial-segment-points",
                     "Midpoint samples per axial H line average.");
   options.AddOption(&probe_points, "-x", "--probe-points",
                     "Flat list of Cartesian probe coordinates in metres.");
   options.Parse();
   if (!options.Good())
   {
      if (Mpi::Root()) { options.PrintUsage(std::cerr); }
      return 2;
   }
   MFEM_VERIFY(Mpi::WorldSize() == 1,
               "the deterministic analytic adapter requires one MPI rank");
   MFEM_VERIFY(order >= 1, "FE order must be positive");
   MFEM_VERIFY(uniform_refinements >= 0, "refinement count must be nonnegative");
   MFEM_VERIFY(inner_radius_m > 0.0 && outer_radius_m > inner_radius_m,
               "annular radii must be positive and ordered");
   MFEM_VERIFY(axial_max_m > axial_min_m,
               "annular axial limits must be ordered");
   MFEM_VERIFY(outer_radius_m < air_radius_m,
               "current source must be inside the air sphere");
   MFEM_VERIFY(probe_points.Size() % 3 == 0,
               "probe point list must contain Cartesian triples");
   MFEM_VERIFY(ampere_points_per_side >= 8,
               "Ampere contour requires at least eight points per side");
   MFEM_VERIFY(compact_normalization_coefficient > 0.0,
               "compact normalization coefficient must be positive");
   MFEM_VERIFY(axial_segment_length_m > 0.0 && axial_segment_points >= 8,
               "axial segment average requires positive length and points");
   MFEM_VERIFY(!(direct_source_rhs && riesz_projected_source_rhs),
               "direct and Riesz-projected source modes are mutually exclusive");

   Mesh serial_mesh(mesh_path, 1, 1);
   int nurbs_conversion_refinements = 0;
   if (serial_mesh.NURBSext)
   {
      serial_mesh.UniformRefinement();
      serial_mesh.SetCurvature(2);
      nurbs_conversion_refinements = 1;
   }
   serial_mesh.EnsureNCMesh();
   for (int level = 0; level < uniform_refinements; ++level)
   {
      serial_mesh.UniformRefinement();
   }
   if (!mesh_is_si)
   {
      serial_mesh.Transform(ScaleToAirRadius);
   }
   ParMesh parallel_mesh(MPI_COMM_WORLD, serial_mesh);
   parallel_mesh.Finalize(true);

   Array<int> current_boundaries;
   Array<int> voltage_boundaries;
   Vector voltage_values;
   ConstantCoefficient inverse_permeability(1.0 / mu0_);
   TeslaSolver solver(parallel_mesh, order, current_boundaries,
                      voltage_boundaries, voltage_values,
                      inverse_permeability, nullptr, AnnularCurrent, nullptr);
   if (direct_source_rhs) { solver.UseDirectSourceRHS(); }
   if (riesz_projected_source_rhs) { solver.UseRieszProjectedSourceRHS(); }
   // At the pinned commit TeslaSolver's constructor allocates ess_bdr_ but
   // only its public Update() populates ess_bdr_tdofs_. The upstream miniapp
   // skips Update() before its first solve. Call the supported lifecycle
   // method here so the declared outer tangential-A condition is assembled.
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
   const real_t h_l2 = h.ComputeL2Error(zero_vector_coefficient);
   const real_t j_l2 = j.ComputeL2Error(zero_vector_coefficient);
   const real_t j_raw_l2 = j_raw.ComputeL2Error(zero_vector_coefficient);
   VectorFunctionCoefficient analytic_current(3, AnnularCurrent);
   const real_t j_raw_callback_l2_error =
      j_raw.ComputeL2Error(analytic_current);
   const real_t radial_width = outer_radius_m - inner_radius_m;
   const real_t axial_width = axial_max_m - axial_min_m;
   const real_t radial_midpoint = 0.5 * (inner_radius_m + outer_radius_m);
   const real_t pi = std::acos(-1.0);
   const real_t analytic_j_l2 = smooth_compact_source
      ? std::abs(compact_normalization_coefficient * current_a) *
        std::sqrt(2.0 * pi * radial_midpoint /
                  (900.0 * radial_width * axial_width))
      : std::abs(current_a) *
        std::sqrt(2.0 * pi * radial_midpoint /
                  (radial_width * axial_width));
   ParGridFunction projector_difference(j.ParFESpace());
   projector_difference = j;
   projector_difference -= j_raw;
   const real_t projector_difference_l2 =
      projector_difference.ComputeL2Error(zero_vector_coefficient);
   const real_t projector_difference_relative =
      projector_difference_l2 /
      std::max(j_raw_l2, std::numeric_limits<real_t>::min());
   const real_t projector_norm_loss_relative =
      (j_raw_l2 - j_l2) /
      std::max(j_raw_l2, std::numeric_limits<real_t>::min());
   const real_t div_b_l2 = b.ComputeDivError(&zero_scalar_coefficient);
   const real_t div_b_relative =
      div_b_l2 * outer_radius_m /
      std::max(b_l2, std::numeric_limits<real_t>::min());
   const real_t raw_weak_divergence =
      WeakDivergenceRelativeResidual(parallel_mesh, j_raw, order);
   const real_t clean_weak_divergence =
      WeakDivergenceRelativeResidual(parallel_mesh, j, order);
   const real_t source_rhs_compatibility =
      SourceRHSCompatibility(parallel_mesh, source_dual, order);
   const real_t raw_cross_section_current =
      CrossSectionCurrent(parallel_mesh, j_raw, cross_section_points);
   const real_t clean_cross_section_current =
      CrossSectionCurrent(parallel_mesh, j, cross_section_points);
   const real_t ampere_contour_current = AmpereContourCurrent(
      parallel_mesh, h, ampere_contour_xz, ampere_points_per_side);
   const real_t ampere_contour_current_2x = AmpereContourCurrent(
      parallel_mesh, h, ampere_contour_xz, 2 * ampere_points_per_side);
   const real_t ampere_contour_current_4x = AmpereContourCurrent(
      parallel_mesh, h, ampere_contour_xz, 4 * ampere_points_per_side);
   Vector callback_position(3);
   callback_position = 0.0;
   callback_position(0) = 0.5 * (inner_radius_m + outer_radius_m);
   Vector callback_value;
   AnnularCurrent(callback_position, callback_value);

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
   metrics << "\"schema_version\":\"mfem-annular-loop-raw/v0\",\n";
   metrics << "\"mesh\":{";
   metrics << "\"elements\":" << parallel_mesh.GetGlobalNE() << ',';
   metrics << "\"vertices\":" << parallel_mesh.GetNV() << ',';
   metrics << "\"boundary_elements\":" << parallel_mesh.GetNBE() << ',';
   metrics << "\"boundary_attribute_max\":"
           << parallel_mesh.bdr_attributes.Max() << ',';
   metrics << "\"air_radius_m\":" << air_radius_m << ',';
   metrics << "\"input_coordinates_si\":"
           << (mesh_is_si ? "true" : "false") << ',';
   metrics << "\"uniform_refinements\":" << uniform_refinements << ',';
   metrics << "\"nurbs_conversion_refinements\":"
           << nurbs_conversion_refinements << "},\n";
   metrics << "\"spaces\":{";
   metrics << "\"A\":{\"family\":\"Nedelec H(curl)\",\"order\":" << order
           << ",\"global_true_dofs\":"
           << a.ParFESpace()->GlobalTrueVSize() << "},";
   metrics << "\"B\":{\"family\":\"Raviart-Thomas H(div)\",\"order\":"
           << order << ",\"global_true_dofs\":"
           << b.ParFESpace()->GlobalTrueVSize() << "},";
   metrics << "\"J\":{\"family\":\"Nedelec H(curl)\",\"order\":" << order
           << ",\"global_true_dofs\":"
           << j.ParFESpace()->GlobalTrueVSize() << "}},\n";
   metrics << "\"norms\":{";
   metrics << "\"A_l2_t_m_sqrt_m3\":" << a_l2 << ',';
   metrics << "\"B_l2_t_sqrt_m3\":" << b_l2 << ',';
   metrics << "\"H_l2_a_per_m_sqrt_m3\":" << h_l2 << ',';
   metrics << "\"J_l2_a_per_m2_sqrt_m3\":" << j_l2 << ',';
   metrics << "\"J_raw_l2_a_per_m2_sqrt_m3\":" << j_raw_l2 << ',';
   metrics << "\"J_callback_analytic_l2_a_per_m2_sqrt_m3\":"
           << analytic_j_l2 << ',';
   metrics << "\"J_raw_callback_l2_error_a_per_m2_sqrt_m3\":"
           << j_raw_callback_l2_error << ',';
   metrics << "\"J_raw_callback_relative_l2_error\":"
           << j_raw_callback_l2_error /
                 std::max(analytic_j_l2,
                          std::numeric_limits<real_t>::min()) << ',';
   metrics << "\"J_projector_difference_l2_a_per_m2_sqrt_m3\":"
           << projector_difference_l2 << ',';
   metrics << "\"J_projector_difference_relative_l2\":"
           << projector_difference_relative << ',';
   metrics << "\"J_projector_norm_loss_relative\":"
           << projector_norm_loss_relative << ',';
   metrics << "\"div_B_l2_t_per_m_sqrt_m3\":" << div_b_l2 << ',';
   metrics << "\"div_B_relative_l2\":" << div_b_relative << ',';
   metrics << "\"J_raw_weak_divergence_relative_algebraic\":"
           << raw_weak_divergence << ',';
   metrics << "\"J_clean_weak_divergence_relative_algebraic\":"
           << clean_weak_divergence << ',';
   metrics << "\"source_rhs_gradient_compatibility_relative_algebraic\":"
           << source_rhs_compatibility << "},\n";
   metrics << "\"source\":{";
   metrics << "\"expected_current_a\":" << current_a << ',';
   metrics << "\"rhs_assembly\":\""
           << (direct_source_rhs
                  ? "ParLinearForm VectorFEDomainLFIntegrator direct callback"
                  : riesz_projected_source_rhs
                     ? "callback H(curl) mass Riesz, upstream divergence "
                       "cleaning, upstream mass dual"
                     : "upstream H(curl) projection and divergence cleaning")
           << "\",";
   metrics << "\"riesz_mass_solve\":{";
   metrics << "\"enabled\":"
           << (riesz_projected_source_rhs ? "true" : "false") << ',';
   metrics << "\"relative_tolerance\":1e-12,";
   metrics << "\"maximum_iterations\":500,";
   metrics << "\"iterations\":" << solver.GetSourceRieszIterations() << ',';
   metrics << "\"final_relative_residual\":"
           << solver.GetSourceRieszFinalResidual() << "},";
   metrics << "\"profile\":\""
           << (smooth_compact_source
                  ? "smooth-compact-polynomial-cross-section"
                  : "uniform-rectangular-cross-section")
           << "\",";
   metrics << "\"compact_normalization_coefficient\":"
           << compact_normalization_coefficient << ',';
   metrics << "\"expected_current_density_a_per_m2\":"
           << callback_value.Norml2() << ',';
   metrics << "\"callback_midpoint_position_m\":";
   WriteVector(metrics, callback_position);
   metrics << ",\"callback_midpoint_a_per_m2\":";
   WriteVector(metrics, callback_value);
   metrics << ',';
   metrics << "\"raw_cross_section_current_a\":"
           << raw_cross_section_current << ',';
   metrics << "\"clean_cross_section_current_a\":"
           << clean_cross_section_current << ',';
   metrics << "\"ampere_contour_xz_m\":";
   WriteVector(metrics, ampere_contour_xz);
   metrics << ",\"ampere_field\":\"Tesla H in Nedelec H(curl)\",";
   metrics << "\"ampere_contour_current_a\":"
           << ampere_contour_current << ',';
   metrics << "\"ampere_contour_current_2x_quadrature_a\":"
           << ampere_contour_current_2x << ',';
   metrics << "\"ampere_contour_current_4x_quadrature_a\":"
           << ampere_contour_current_4x << "},\n";
   metrics << "\"probes\":[";
   for (int probe = 0; probe < probe_points.Size() / 3; ++probe)
   {
      if (probe > 0) { metrics << ','; }
      Vector position(probe_points.GetData() + 3 * probe, 3);
      const Vector a_value = Evaluate(parallel_mesh, a, position);
      const Vector b_value = Evaluate(parallel_mesh, b, position);
      const Vector h_value = Evaluate(parallel_mesh, h, position);
      const Vector j_value = Evaluate(parallel_mesh, j, position);
      const Vector j_raw_value = Evaluate(parallel_mesh, j_raw, position);
      metrics << "{\"position_m\":";
      WriteVector(metrics, position);
      metrics << ",\"A_t_m\":";
      WriteVector(metrics, a_value);
      metrics << ",\"B_t\":";
      WriteVector(metrics, b_value);
      metrics << ",\"H_a_per_m\":";
      WriteVector(metrics, h_value);
      metrics << ",\"axial_segment_length_m\":"
              << axial_segment_length_m;
      metrics << ",\"axial_segment_average_Bz_t\":"
              << AxialSegmentAverageBz(parallel_mesh, h, position,
                                       axial_segment_length_m,
                                       axial_segment_points);
      metrics << ",\"J_a_per_m2\":";
      WriteVector(metrics, j_value);
      metrics << ",\"J_raw_a_per_m2\":";
      WriteVector(metrics, j_raw_value);
      metrics << '}';
   }
   metrics << "]\n}\n";

   return 0;
}
