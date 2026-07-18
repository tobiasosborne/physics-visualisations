// Thin MFEM 4.9 adapter for the frozen closed-circuit current-transfer contract.
//
// MFEM owns the Raviart--Thomas and L2 spaces, finite-element forms, submesh
// transfer, block operator, MINRES solve, and Hypre preconditioners.  This file
// only maps already admitted SI metadata and emits diagnostics.  It must never
// be used to rescale a solved field.  The Python boundary validates all input
// hashes before invoking this executable and independently validates its output.

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>

using namespace mfem;

namespace
{

bool IsLowerHexSha256(const std::string &value)
{
   return value.size() == 64 &&
          std::all_of(value.begin(), value.end(), [](const char character)
   {
      return (character >= '0' && character <= '9') ||
             (character >= 'a' && character <= 'f');
   });
}

bool Contains(const Array<int> &values, const int sought)
{
   for (const int value : values)
   {
      if (value == sought) { return true; }
   }
   return false;
}

real_t GlobalNorm(const Vector &vector, MPI_Comm communicator)
{
   const real_t local = vector * vector;
   real_t global = 0.0;
   MPI_Allreduce(&local, &global, 1, MPITypeMap<real_t>::mpi_type,
                 MPI_SUM, communicator);
   return std::sqrt(global);
}

real_t GlobalSum(const real_t value, MPI_Comm communicator)
{
   real_t result = 0.0;
   MPI_Allreduce(&value, &result, 1, MPITypeMap<real_t>::mpi_type,
                 MPI_SUM, communicator);
   return result;
}

void WriteGridFunction(const std::filesystem::path &path,
                       const ParGridFunction &field)
{
   std::ofstream output(path);
   MFEM_VERIFY(output.good(), "could not open current GridFunction output");
   output << std::setprecision(17);
   field.SaveAsOne(output);
}

void WriteMesh(const std::filesystem::path &path, const ParMesh &mesh)
{
   std::ofstream output(path);
   MFEM_VERIFY(output.good(), "could not open parent mesh output");
   output << std::setprecision(17);
   mesh.PrintAsOne(output);
}

void RequireExactAttributes(const ParMesh &mesh,
                            const Array<int> &metal_attributes,
                            const int semiconductor_attribute,
                            const Array<int> &interface_attributes,
                            const int conductor_exterior_attribute,
                            const int air_attribute,
                            const int air_outer_attribute)
{
   MFEM_VERIFY(mesh.Dimension() == 3 && mesh.SpaceDimension() == 3,
               "current-transfer mesh must be Cartesian 3D");
   MFEM_VERIFY(metal_attributes.Size() == 11,
               "the frozen metal path has eleven volume attributes");
   MFEM_VERIFY(interface_attributes.Size() == 12,
               "the frozen closed cycle has twelve interface attributes");
   MFEM_VERIFY(Contains(mesh.attributes, semiconductor_attribute),
               "semiconductor volume attribute is absent");
   MFEM_VERIFY(mesh.attributes.Size() == 13 &&
               Contains(mesh.attributes, air_attribute),
               "the exact thirteen volume attributes were not preserved");
   for (const int attribute : metal_attributes)
   {
      MFEM_VERIFY(Contains(mesh.attributes, attribute),
                  "metal volume attribute is absent");
   }
   for (const int attribute : interface_attributes)
   {
      MFEM_VERIFY(Contains(mesh.bdr_attributes, attribute),
                  "interface boundary attribute is absent");
   }
   MFEM_VERIFY(Contains(mesh.bdr_attributes, conductor_exterior_attribute),
               "conductor-air boundary attribute is absent");
   MFEM_VERIFY(mesh.bdr_attributes.Size() == 14 &&
               Contains(mesh.bdr_attributes, air_outer_attribute),
               "the exact fourteen boundary attributes were not preserved");
}

void RestoreParentBoundaryAttributes(const ParMesh &parent, ParSubMesh &submesh)
{
   std::map<int, int> parent_face_attribute;
   for (int boundary = 0; boundary < parent.GetNBE(); ++boundary)
   {
      const int face = parent.GetBdrElementFaceIndex(boundary);
      const int attribute = parent.GetBdrAttribute(boundary);
      const auto [iterator, inserted] =
         parent_face_attribute.emplace(face, attribute);
      MFEM_VERIFY(inserted || iterator->second == attribute,
                  "one parent face has conflicting boundary attributes");
   }
   const Array<int> &parent_faces = submesh.GetParentFaceIDMap();
   for (int boundary = 0; boundary < submesh.GetNBE(); ++boundary)
   {
      const int submesh_face = submesh.GetBdrElementFaceIndex(boundary);
      MFEM_VERIFY(submesh_face >= 0 && submesh_face < parent_faces.Size(),
                  "submesh boundary face map is invalid");
      const auto iterator = parent_face_attribute.find(parent_faces[submesh_face]);
      MFEM_VERIFY(iterator != parent_face_attribute.end(),
                  "submesh boundary is not a named parent boundary");
      submesh.SetBdrAttribute(boundary, iterator->second);
   }
   submesh.SetAttributes(false, true);
}

int InterfaceOrientationSign(ParMesh &mesh, const int attribute,
                             const Vector &forward_normal)
{
   int local_sign = 0;
   for (int boundary = 0; boundary < mesh.GetNBE(); ++boundary)
   {
      if (mesh.GetBdrAttribute(boundary) != attribute) { continue; }
      ElementTransformation *transformation =
         mesh.GetBdrElementTransformation(boundary);
      const IntegrationPoint &center =
         Geometries.GetCenter(mesh.GetBdrElementGeometry(boundary));
      transformation->SetIntPoint(&center);
      Vector scaled_normal(3);
      CalcOrtho(transformation->Jacobian(), scaled_normal);
      const real_t dot = scaled_normal * forward_normal;
      MFEM_VERIFY(dot != 0.0,
                  "interface triangle normal is perpendicular to its contract");
      const int sign = dot > 0.0 ? 1 : -1;
      MFEM_VERIFY(local_sign == 0 || local_sign == sign,
                  "interface triangle orientations are inconsistent");
      local_sign = sign;
   }
   int global_min = 0;
   int global_max = 0;
   MPI_Allreduce(&local_sign, &global_min, 1, MPI_INT, MPI_MIN,
                 mesh.GetComm());
   MPI_Allreduce(&local_sign, &global_max, 1, MPI_INT, MPI_MAX,
                 mesh.GetComm());
   // This adapter is intentionally serial for the first acceptance artifact.
   MFEM_VERIFY(global_min == global_max && global_min != 0,
               "interface orientation could not be established");
   return global_min;
}

real_t BoundaryFlux(const ParFiniteElementSpace &space,
                    const ParGridFunction &field, const int attribute)
{
   Array<int> marker(space.GetParMesh()->bdr_attributes.Max());
   marker = 0;
   marker[attribute - 1] = 1;
   ConstantCoefficient one(1.0);
   ParLinearForm functional(const_cast<ParFiniteElementSpace *>(&space));
   functional.AddBoundaryIntegrator(
      new VectorFEBoundaryFluxLFIntegrator(one), marker);
   functional.Assemble();
   return GlobalSum(functional * field, space.GetComm());
}

struct CompatibilityMetrics
{
   real_t exterior_flux_a;
   real_t integrated_divergence_a;
   real_t compatibility_residual_a;
   real_t weak_divergence_relative;
};

CompatibilityMetrics ComputeCompatibility(
   ParMesh &mesh, ParFiniteElementSpace &current_space,
   ParGridFunction &current, const int order,
   const int conductor_exterior_attribute, const real_t cycle_current_a)
{
   L2_FECollection l2_collection(order, mesh.Dimension());
   ParFiniteElementSpace multiplier_space(&mesh, &l2_collection);
   ParMixedBilinearForm divergence(&current_space, &multiplier_space);
   divergence.AddDomainIntegrator(new VectorFEDivergenceIntegrator);
   divergence.Assemble();
   divergence.Finalize();
   std::unique_ptr<HypreParMatrix> matrix(divergence.ParallelAssemble());
   Vector current_true;
   current.GetTrueDofs(current_true);
   Vector weak_divergence(multiplier_space.TrueVSize());
   matrix->Mult(current_true, weak_divergence);

   ConstantCoefficient one(1.0);
   ParGridFunction constant(&multiplier_space);
   constant.ProjectCoefficient(one);
   Vector constant_true;
   constant.GetTrueDofs(constant_true);
   const real_t integrated_divergence =
      GlobalSum(constant_true * weak_divergence, mesh.GetComm());
   const real_t exterior_flux =
      BoundaryFlux(current_space, current, conductor_exterior_attribute);
   const real_t denominator = std::max(
      std::abs(cycle_current_a), std::numeric_limits<real_t>::min());
   return {
      exterior_flux,
      integrated_divergence,
      exterior_flux + integrated_divergence,
      GlobalNorm(weak_divergence, mesh.GetComm()) / denominator
   };
}

void WriteReaderPreflight(
   const std::filesystem::path &path, const char *manifest_sha256,
   const char *mesh_sha256, const char *topology_sha256,
   const ParMesh &mesh, const ParFiniteElementSpace &current_space,
   const ParFiniteElementSpace &multiplier_space)
{
   if (!Mpi::Root()) { return; }
   std::ofstream output(path);
   MFEM_VERIFY(output.good(), "could not open reader-preflight.json");
   output << "{\n"
          << "  \"schema_version\": \"mfem-current-transfer-reader-preflight/v0\",\n"
          << "  \"status\": \"reader-api-compatible\",\n"
          << "  \"input_manifest_sha256\": \"" << manifest_sha256 << "\",\n"
          << "  \"mesh_sha256\": \"" << mesh_sha256 << "\",\n"
          << "  \"topology_sha256\": \"" << topology_sha256 << "\",\n"
          << "  \"mfem\": {\"version\": \"4.9\", \"mpi_ranks\": 1},\n"
          << "  \"mesh\": {\"dimension\": 3, \"coordinate_unit\": \"m\", "
          << "\"element_count\": " << mesh.GetNE() << "},\n"
          << "  \"finite_element_api\": {\"current_family\": \"Raviart-Thomas\", "
          << "\"current_true_dofs\": " << current_space.GlobalTrueVSize() << ", "
          << "\"multiplier_family\": \"discontinuous-L2\", "
          << "\"multiplier_true_dofs\": " << multiplier_space.GlobalTrueVSize()
          << "},\n"
          << "  \"claims\": {\"hdiv_field_generated\": false, "
          << "\"current_transfer_accepted\": false, "
          << "\"magnetic_solve_performed\": false, "
          << "\"accepted_physics\": false}\n"
          << "}\n";
}

void WriteSolverObservables(
   const std::filesystem::path &path, const char *manifest_sha256,
   const char *source_sha256, const char *source_chunk_sha256,
   const char *state_id, const char *mesh_sha256,
   const char *topology_sha256, const ParMesh &mesh,
   const int order, const HYPRE_BigInt current_true_dofs,
   const HYPRE_BigInt multiplier_true_dofs,
   const bool converged, const int iterations, const int maximum_iterations,
   const real_t relative_residual, const real_t relative_tolerance,
   const real_t axis_current_density, const real_t cycle_current,
   const Array<int> &interface_attributes,
   const Vector &interface_fluxes, const CompatibilityMetrics &compatibility)
{
   if (!Mpi::Root()) { return; }
   std::ofstream output(path);
   MFEM_VERIFY(output.good(), "could not open solver-observables.json");
   output << std::setprecision(17)
          << "{\n"
          << "  \"schema_version\": \"mfem-current-transfer-solver-observables/v0\",\n"
          << "  \"status\": \"" << (converged ? "converged" : "nonconverged")
          << "\",\n"
          << "  \"input_manifest_sha256\": \"" << manifest_sha256 << "\",\n"
          << "  \"source\": {\"index_sha256\": \"" << source_sha256
          << "\", \"state_analysis_chunk_sha256\": \"" << source_chunk_sha256
          << "\", \"state_id\": \"" << state_id
          << "\", \"axis_current_density_a_per_m2\": " << axis_current_density
          << ", \"cycle_current_a\": " << cycle_current
          << ", \"post_solve_rescaled\": false},\n"
          << "  \"mesh\": {\"artifact_sha256\": \"" << mesh_sha256
          << "\", \"topology_sha256\": \"" << topology_sha256
          << "\", \"dimension\": 3, \"coordinate_unit\": \"m\", "
          << "\"element_count\": " << mesh.GetNE() << "},\n"
          << "  \"finite_elements\": {\"current_family\": \"Raviart-Thomas\", "
          << "\"current_conformity\": \"H(div)\", \"current_order\": " << order
          << ", \"multiplier_family\": \"discontinuous-L2\", "
          << "\"multiplier_order\": " << order
          << ", \"current_true_dofs\": " << current_true_dofs
          << ", \"multiplier_true_dofs\": " << multiplier_true_dofs << "},\n"
          << "  \"solver\": {\"name\": \"MFEM MINRES\", "
          << "\"algebra_owner\": \"MFEM/Hypre\", \"converged\": "
          << (converged ? "true" : "false")
          << ", \"iterations\": " << iterations
          << ", \"maximum_iterations\": " << maximum_iterations
          << ", \"relative_residual\": " << relative_residual
          << ", \"relative_tolerance\": " << relative_tolerance << "},\n"
          << "  \"interface_fluxes\": [\n";
   for (int index = 0; index < interface_attributes.Size(); ++index)
   {
      output << "    {\"physical_tag\": " << interface_attributes[index]
             << ", \"forward_integrated_current_a\": "
             << interface_fluxes[index] << "}"
             << (index + 1 == interface_attributes.Size() ? "\n" : ",\n");
   }
   output << "  ],\n"
          << "  \"compatibility\": {\"unit\": \"A\", "
          << "\"exterior_normal_flux_a\": " << compatibility.exterior_flux_a
          << ", \"integrated_volume_divergence_a\": "
          << compatibility.integrated_divergence_a
          << ", \"net_compatibility_residual_a\": "
          << compatibility.compatibility_residual_a
          << ", \"weak_divergence_relative_error\": "
          << compatibility.weak_divergence_relative << "},\n"
          << "  \"claims\": {\"magnetic_solve_performed\": false, "
          << "\"post_solve_rescaled\": false}\n"
          << "}\n";
}

} // namespace

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();

   const char *mesh_path = nullptr;
   const char *output_directory = nullptr;
   const char *input_manifest_sha256 = nullptr;
   const char *source_index_sha256 = nullptr;
   const char *source_state_chunk_sha256 = nullptr;
   const char *mesh_sha256 = nullptr;
   const char *topology_sha256 = nullptr;
   const char *state_id = nullptr;
   int order = 1;
   int maximum_iterations = 2000;
   int semiconductor_attribute = 1;
   int conductor_exterior_attribute = 301;
   int air_attribute = 100;
   int air_outer_attribute = 302;
   real_t relative_tolerance = 1e-12;
   real_t axis_current_density_a_per_m2 = 0.0;
   real_t cycle_current_a = 0.0;
   bool preflight_only = false;
   Array<int> metal_attributes;
   Array<int> interface_attributes;
   Vector interface_forward_normals;

   OptionsParser options(argc, argv);
   options.AddOption(&mesh_path, "-m", "--mesh", "Exact Gmsh MSH 2.2 mesh.");
   options.AddOption(&output_directory, "-o", "--output-directory",
                     "Existing evidence directory.");
   options.AddOption(&input_manifest_sha256, "-ih", "--input-manifest-sha256",
                     "Validated adapter-input SHA-256.");
   options.AddOption(&source_index_sha256, "-sh", "--source-index-sha256",
                     "Admitted source-index SHA-256.");
   options.AddOption(&source_state_chunk_sha256, "-ch",
                     "--source-state-chunk-sha256",
                     "Selected analysis-chunk SHA-256.");
   options.AddOption(&mesh_sha256, "-mh", "--mesh-sha256",
                     "Exact MSH-byte SHA-256.");
   options.AddOption(&topology_sha256, "-th", "--topology-sha256",
                     "Exact topology SHA-256.");
   options.AddOption(&state_id, "-s", "--state-id", "Selected state id.");
   options.AddOption(&axis_current_density_a_per_m2, "-j", 
                     "--axis-current-density-a-per-m2", "Signed SI J axis.");
   options.AddOption(&cycle_current_a, "-I", "--cycle-current-a",
                     "Signed cycle current in amperes.");
   options.AddOption(&order, "-p", "--order", "RT and L2 order.");
   options.AddOption(&maximum_iterations, "-mi", "--maximum-iterations",
                     "MFEM MINRES maximum iterations.");
   options.AddOption(&relative_tolerance, "-rt", "--relative-tolerance",
                     "MFEM MINRES relative tolerance.");
   options.AddOption(&semiconductor_attribute, "-sa",
                     "--semiconductor-attribute", "Semiconductor volume tag.");
   options.AddOption(&metal_attributes, "-ma", "--metal-attributes",
                     "Eleven metal volume tags in path order.");
   options.AddOption(&interface_attributes, "-ia", "--interface-attributes",
                     "Twelve interface tags in cycle order.");
   options.AddOption(&interface_forward_normals, "-in",
                     "--interface-forward-normals",
                     "Twelve flattened SI-frame forward normal triples.");
   options.AddOption(&conductor_exterior_attribute, "-ea",
                     "--conductor-exterior-attribute",
                     "Conductor-air boundary tag.");
   options.AddOption(&air_attribute, "-aa", "--air-attribute",
                     "Surrounding-air volume tag.");
   options.AddOption(&air_outer_attribute, "-oa", "--air-outer-attribute",
                     "Outer-air boundary tag.");
   options.AddOption(&preflight_only, "-pf", "--preflight-only",
                     "-solve", "--solve",
                     "Read mesh and instantiate FE APIs without a field solve.",
                     "Run the activated mixed transfer solve.");
   options.Parse();
   if (!options.Good())
   {
      if (Mpi::Root()) { options.PrintUsage(std::cerr); }
      return 2;
   }
   MFEM_VERIFY(Mpi::WorldSize() == 1,
               "the first accepted transfer requires exactly one MPI rank");
   MFEM_VERIFY(mesh_path && output_directory && input_manifest_sha256 &&
               source_index_sha256 && source_state_chunk_sha256 &&
               mesh_sha256 && topology_sha256 && state_id,
               "all content-addressed input arguments are required");
   MFEM_VERIFY(IsLowerHexSha256(input_manifest_sha256) &&
               IsLowerHexSha256(source_index_sha256) &&
               IsLowerHexSha256(source_state_chunk_sha256) &&
               IsLowerHexSha256(mesh_sha256) &&
               IsLowerHexSha256(topology_sha256),
               "all SHA-256 arguments must be lowercase hexadecimal");
   MFEM_VERIFY(order >= 1 && maximum_iterations >= 1,
               "finite-element order and maximum iterations must be positive");
   MFEM_VERIFY(relative_tolerance == 1e-12,
               "the frozen mixed linear tolerance changed");
   MFEM_VERIFY(interface_forward_normals.Size() == 36,
               "twelve Cartesian interface normals are required");
   MFEM_VERIFY(std::isfinite(axis_current_density_a_per_m2) &&
               std::isfinite(cycle_current_a) && cycle_current_a != 0.0,
               "the signed current inputs must be finite and nonzero");

   const std::filesystem::path output_path(output_directory);
   MFEM_VERIFY(std::filesystem::is_directory(output_path),
               "output directory must already exist");
   Mesh serial_mesh(mesh_path, 1, 1);
   ParMesh parent_mesh(MPI_COMM_WORLD, serial_mesh);
   parent_mesh.Finalize(true);
   RequireExactAttributes(parent_mesh, metal_attributes,
                          semiconductor_attribute, interface_attributes,
                          conductor_exterior_attribute, air_attribute,
                          air_outer_attribute);

   RT_FECollection parent_rt_collection(order, parent_mesh.Dimension());
   L2_FECollection parent_l2_collection(order, parent_mesh.Dimension());
   ParFiniteElementSpace parent_current_space(&parent_mesh,
                                               &parent_rt_collection);
   ParFiniteElementSpace parent_multiplier_space(&parent_mesh,
                                                  &parent_l2_collection);
   WriteReaderPreflight(output_path / "reader-preflight.json",
                        input_manifest_sha256, mesh_sha256, topology_sha256,
                        parent_mesh, parent_current_space,
                        parent_multiplier_space);
   if (preflight_only) { return 0; }

   ParSubMesh metal_mesh =
      ParSubMesh::CreateFromDomain(parent_mesh, metal_attributes);
   RestoreParentBoundaryAttributes(parent_mesh, metal_mesh);
   Array<int> semiconductor_attributes(1);
   semiconductor_attributes[0] = semiconductor_attribute;
   ParSubMesh semiconductor_mesh =
      ParSubMesh::CreateFromDomain(parent_mesh, semiconductor_attributes);

   const int cathode_interface_attribute = interface_attributes[0];
   const int anode_interface_attribute =
      interface_attributes[interface_attributes.Size() - 1];
   for (const int attribute : metal_mesh.bdr_attributes)
   {
      MFEM_VERIFY(attribute == cathode_interface_attribute ||
                  attribute == anode_interface_attribute ||
                  attribute == conductor_exterior_attribute,
                  "metal submesh has an unclassified boundary");
   }

   RT_FECollection rt_collection(order, parent_mesh.Dimension());
   L2_FECollection l2_collection(order, parent_mesh.Dimension());
   ParFiniteElementSpace metal_current_space(&metal_mesh, &rt_collection);
   ParFiniteElementSpace multiplier_space(&metal_mesh, &l2_collection);
   ParGridFunction metal_current(&metal_current_space);
   metal_current = 0.0;
   Vector current_axis(3);
   current_axis = 0.0;
   current_axis[0] = axis_current_density_a_per_m2;
   VectorConstantCoefficient terminal_current(current_axis);
   PWVectorCoefficient boundary_current(3);
   boundary_current.UpdateCoefficient(cathode_interface_attribute,
                                      terminal_current);
   boundary_current.UpdateCoefficient(anode_interface_attribute,
                                      terminal_current);
   Array<int> essential_boundary(metal_mesh.bdr_attributes.Max());
   essential_boundary = 0;
   essential_boundary[cathode_interface_attribute - 1] = 1;
   essential_boundary[anode_interface_attribute - 1] = 1;
   essential_boundary[conductor_exterior_attribute - 1] = 1;
   metal_current.ProjectBdrCoefficientNormal(boundary_current,
                                              essential_boundary);
   Array<int> essential_current_tdofs;
   metal_current_space.GetEssentialTrueDofs(essential_boundary,
                                             essential_current_tdofs);

   ConstantCoefficient one(1.0);
   ParBilinearForm mass(&metal_current_space);
   mass.AddDomainIntegrator(new VectorFEMassIntegrator(one));
   mass.Assemble();
   mass.Finalize();
   ParMixedBilinearForm divergence(&metal_current_space, &multiplier_space);
   divergence.AddDomainIntegrator(new VectorFEDivergenceIntegrator);
   divergence.Assemble();
   divergence.Finalize();

   ParLinearForm zero_current_rhs(&metal_current_space);
   zero_current_rhs = 0.0;
   zero_current_rhs.Assemble();
   ParLinearForm zero_divergence_rhs(&multiplier_space);
   zero_divergence_rhs = 0.0;
   zero_divergence_rhs.Assemble();
   Array<int> no_multiplier_essential_tdofs;
   OperatorHandle mass_operator;
   OperatorHandle divergence_operator;
   Vector current_true, mass_rhs;
   Vector divergence_current_true, divergence_rhs;
   mass.FormLinearSystem(essential_current_tdofs, metal_current,
                         zero_current_rhs, mass_operator,
                         current_true, mass_rhs);
   divergence.FormRectangularLinearSystem(
      essential_current_tdofs, no_multiplier_essential_tdofs,
      metal_current, zero_divergence_rhs, divergence_operator,
      divergence_current_true, divergence_rhs);
   MFEM_VERIFY(current_true.Size() == divergence_current_true.Size(),
               "mixed forms disagree on current true-dof cardinality");
   divergence_current_true -= current_true;
   MFEM_VERIFY(divergence_current_true.Normlinf() == 0.0,
               "mixed forms disagree on prescribed current true dofs");

   auto *M = dynamic_cast<HypreParMatrix *>(mass_operator.Ptr());
   auto *B = dynamic_cast<HypreParMatrix *>(divergence_operator.Ptr());
   MFEM_VERIFY(M && B, "MFEM did not assemble Hypre parallel matrices");
   Array<int> block_offsets(3);
   block_offsets[0] = 0;
   block_offsets[1] = metal_current_space.TrueVSize();
   block_offsets[2] = multiplier_space.TrueVSize();
   block_offsets.PartialSum();
   BlockVector solution(block_offsets);
   BlockVector right_hand_side(block_offsets);
   solution = 0.0;
   solution.GetBlock(0) = current_true;
   right_hand_side.GetBlock(0) = mass_rhs;
   right_hand_side.GetBlock(1) = divergence_rhs;

   TransposeOperator transpose_divergence(B);
   BlockOperator mixed_operator(block_offsets);
   mixed_operator.SetBlock(0, 0, M);
   mixed_operator.SetBlock(0, 1, &transpose_divergence);
   mixed_operator.SetBlock(1, 0, B);

   HypreParVector mass_diagonal(MPI_COMM_WORLD, M->GetGlobalNumRows(),
                                M->GetRowStarts());
   M->GetDiag(mass_diagonal);
   std::unique_ptr<HypreParMatrix> inverse_mass_divergence_transpose(
      B->Transpose());
   inverse_mass_divergence_transpose->InvScaleRows(mass_diagonal);
   std::unique_ptr<HypreParMatrix> schur(
      ParMult(B, inverse_mass_divergence_transpose.get()));
   HypreDiagScale inverse_mass(*M);
   HypreBoomerAMG inverse_schur_base(*schur);
   OrthoSolver inverse_schur(MPI_COMM_WORLD);
   inverse_schur.SetSolver(inverse_schur_base);
   inverse_mass.iterative_mode = false;
   inverse_schur.iterative_mode = false;
   BlockDiagonalPreconditioner preconditioner(block_offsets);
   preconditioner.SetDiagonalBlock(0, &inverse_mass);
   preconditioner.SetDiagonalBlock(1, &inverse_schur);

   MINRESSolver solver(MPI_COMM_WORLD);
   solver.SetOperator(mixed_operator);
   solver.SetPreconditioner(preconditioner);
   solver.SetRelTol(relative_tolerance);
   solver.SetAbsTol(0.0);
   solver.SetMaxIter(maximum_iterations);
   solver.SetPrintLevel(1);
   solver.Mult(right_hand_side, solution);
   BlockVector residual(block_offsets);
   mixed_operator.Mult(solution, residual);
   residual -= right_hand_side;
   const real_t relative_residual =
      GlobalNorm(residual, MPI_COMM_WORLD) /
      std::max(GlobalNorm(right_hand_side, MPI_COMM_WORLD),
               std::numeric_limits<real_t>::min());

   metal_current.Distribute(solution.GetBlock(0));
   ParFiniteElementSpace semiconductor_current_space(&semiconductor_mesh,
                                                       &rt_collection);
   ParGridFunction semiconductor_current(&semiconductor_current_space);
   semiconductor_current.ProjectCoefficient(terminal_current);
   ParGridFunction parent_current(&parent_current_space);
   parent_current = 0.0;
   ParSubMesh::Transfer(semiconductor_current, parent_current);
   ParSubMesh::Transfer(metal_current, parent_current);

   Vector interface_fluxes(interface_attributes.Size());
   for (int index = 0; index < interface_attributes.Size(); ++index)
   {
      Vector forward_normal(const_cast<real_t *>(
                               interface_forward_normals.GetData() + 3 * index),
                            3);
      const int sign = InterfaceOrientationSign(
         parent_mesh, interface_attributes[index], forward_normal);
      interface_fluxes[index] = sign * BoundaryFlux(
         parent_current_space, parent_current, interface_attributes[index]);
   }
   const CompatibilityMetrics compatibility = ComputeCompatibility(
      parent_mesh, parent_current_space, parent_current, order,
      conductor_exterior_attribute, cycle_current_a);

   WriteGridFunction(output_path / "closed-circuit-current.gf", parent_current);
   WriteMesh(output_path / "closed-circuit-parent.mesh", parent_mesh);
   WriteSolverObservables(
      output_path / "solver-observables.json", input_manifest_sha256,
      source_index_sha256, source_state_chunk_sha256, state_id,
      mesh_sha256, topology_sha256, parent_mesh, order,
      metal_current_space.GlobalTrueVSize(),
      multiplier_space.GlobalTrueVSize(), solver.GetConverged(),
      solver.GetNumIterations(), maximum_iterations, relative_residual,
      relative_tolerance, axis_current_density_a_per_m2, cycle_current_a,
      interface_attributes, interface_fluxes, compatibility);
   return solver.GetConverged() && relative_residual <= relative_tolerance ? 0 : 3;
}
