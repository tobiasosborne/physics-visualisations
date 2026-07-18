// Hash-distinct D1 producer wrapper around the frozen MFEM 4.9 Tesla adapter.
// MFEM owns all FE spaces, source Riesz projection, divergence cleaning,
// curl-curl assembly, AMS/PCG algebra, field recovery, discrete curl, and
// boundary-flux forms. Observations occur synchronously after Solve() and
// before the frozen adapter serializes any mesh or GridFunction.

#include "tesla_solver.hpp"
#include "pfem_extras.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <string>

using namespace mfem;
using namespace mfem::common;
using namespace mfem::electromagnetics;

namespace
{

constexpr int outer_attribute = 1;
constexpr int source_attribute = 101;
constexpr int disk_attributes[] = {102, 103, 104};
constexpr int ordinary_quadrature_order = 4;
constexpr int high_quadrature_order = 8;

struct ResidualAudit
{
   real_t mass_times_h_norm;
   real_t rhs_norm;
   real_t residual_norm;
   real_t relative_residual;
};

struct FluxRepeat
{
   real_t ordinary;
   real_t high;
   real_t relative_change;
};

real_t D1GlobalNorm(const Vector &values, MPI_Comm comm)
{
   const real_t local = values * values;
   real_t global = 0.0;
   MPI_Allreduce(&local, &global, 1, MPITypeMap<real_t>::mpi_type,
                 MPI_SUM, comm);
   return std::sqrt(global);
}

Array<int> OuterOnlyMarker(const ParMesh &mesh)
{
   MFEM_VERIFY(mesh.bdr_attributes.Max() >= 104,
               "D1 mesh boundary attributes are incomplete");
   Array<int> marker(mesh.bdr_attributes.Max());
   marker = 0;
   marker[outer_attribute - 1] = 1;
   return marker;
}

real_t WeakDivergenceOuterOnly(ParMesh &mesh,
                               const ParGridFunction &field, int order)
{
   H1_ParFESpace h1_space(&mesh, order, mesh.Dimension());
   ParMixedBilinearForm weak_div(field.ParFESpace(), &h1_space);
   auto *integrator = new VectorFEWeakDivergenceIntegrator;
   const int integration_order =
      mesh.GetTypicalElementTransformation()->OrderW() + 2 * order;
   integrator->SetIntRule(&IntRules.Get(
      mesh.GetTypicalElementGeometry(), integration_order));
   weak_div.AddDomainIntegrator(integrator);
   weak_div.Assemble();
   weak_div.Finalize();
   ParGridFunction weak_residual(&h1_space);
   weak_div.Mult(field, weak_residual);
   Vector weak_true;
   Vector field_true;
   weak_residual.GetTrueDofs(weak_true);
   field.GetTrueDofs(field_true);
   Array<int> outer_true_dofs;
   h1_space.GetEssentialTrueDofs(OuterOnlyMarker(mesh), outer_true_dofs);
   for (int i = 0; i < outer_true_dofs.Size(); ++i)
   {
      weak_true(outer_true_dofs[i]) = 0.0;
   }
   return D1GlobalNorm(weak_true, mesh.GetComm()) /
      std::max(D1GlobalNorm(field_true, mesh.GetComm()),
               std::numeric_limits<real_t>::min());
}

real_t SourceCompatibilityOuterOnly(ParMesh &mesh,
                                    const ParGridFunction &source_dual,
                                    int order)
{
   H1_ParFESpace h1_space(&mesh, order, mesh.Dimension());
   ParDiscreteGradOperator gradient(&h1_space, source_dual.ParFESpace());
   gradient.Assemble();
   gradient.Finalize();
   ParGridFunction compatibility(&h1_space);
   gradient.MultTranspose(source_dual, compatibility);
   Vector compatibility_true;
   Vector source_true;
   compatibility.GetTrueDofs(compatibility_true);
   source_dual.GetTrueDofs(source_true);
   Array<int> outer_true_dofs;
   h1_space.GetEssentialTrueDofs(OuterOnlyMarker(mesh), outer_true_dofs);
   for (int i = 0; i < outer_true_dofs.Size(); ++i)
   {
      compatibility_true(outer_true_dofs[i]) = 0.0;
   }
   return D1GlobalNorm(compatibility_true, mesh.GetComm()) /
      std::max(D1GlobalNorm(source_true, mesh.GetComm()),
               std::numeric_limits<real_t>::min());
}

ResidualAudit TrueDofResidual(ParBilinearForm &mass,
                              const ParGridFunction &stored_h,
                              const ParGridFunction &rhs_dual)
{
   ParGridFunction h_copy(stored_h.ParFESpace());
   h_copy = stored_h;
   ParGridFunction rhs_copy(rhs_dual.ParFESpace());
   rhs_copy = rhs_dual;
   Array<int> no_essential_true_dofs;
   HypreParMatrix true_mass;
   Vector h_true;
   Vector rhs_true;
   mass.FormLinearSystem(no_essential_true_dofs, h_copy, rhs_copy,
                         true_mass, h_true, rhs_true, 1);
   Vector mass_times_h(rhs_true.Size());
   true_mass.Mult(h_true, mass_times_h);
   Vector residual(mass_times_h);
   residual -= rhs_true;
   const real_t rhs_norm = rhs_true.Norml2();
   const real_t residual_norm = residual.Norml2();
   return {mass_times_h.Norml2(), rhs_norm, residual_norm,
           residual_norm /
              std::max(rhs_norm, std::numeric_limits<real_t>::min())};
}

real_t BoundaryFlux(ParFiniteElementSpace &space,
                    const ParGridFunction &field,
                    int attribute,
                    int quadrature_order)
{
   ParMesh *mesh = space.GetParMesh();
   MFEM_VERIFY(mesh != nullptr, "boundary functional requires a ParMesh");
   MFEM_VERIFY(attribute >= 1 && attribute <= mesh->bdr_attributes.Max(),
               "boundary functional attribute is absent");
   Array<int> marker(mesh->bdr_attributes.Max());
   marker = 0;
   marker[attribute - 1] = 1;
   ConstantCoefficient one(1.0);
   ParLinearForm functional(&space);
   auto *integrator = new VectorFEBoundaryFluxLFIntegrator(one);
   const IntegrationRule &rule =
      IntRules.Get(Geometry::TRIANGLE, quadrature_order);
   integrator->SetIntRule(&rule);
   functional.AddBoundaryIntegrator(integrator, marker);
   functional.Assemble();
   return functional(field);
}

FluxRepeat RepeatedBoundaryFlux(ParFiniteElementSpace &space,
                                const ParGridFunction &field,
                                int attribute)
{
   const real_t ordinary = BoundaryFlux(
      space, field, attribute, ordinary_quadrature_order);
   const real_t high = BoundaryFlux(
      space, field, attribute, high_quadrature_order);
   const real_t relative = std::abs(high - ordinary) /
      std::max(std::abs(high), std::numeric_limits<real_t>::min());
   return {ordinary, high, relative};
}

void WriteResidual(std::ostream &output, const ResidualAudit &audit)
{
   output << "{\"mass_times_stored_h_norm\":"
          << audit.mass_times_h_norm << ",\"rhs_norm\":" << audit.rhs_norm
          << ",\"residual_norm\":" << audit.residual_norm
          << ",\"denominator\":"
             "\"max(rhs_l2,min_positive_float64)\","
             "\"relative_residual\":" << audit.relative_residual << '}';
}

void WriteFlux(std::ostream &output, const FluxRepeat &flux)
{
   output << "{\"ordinary\":" << flux.ordinary
          << ",\"high\":" << flux.high
          << ",\"relative_change\":" << flux.relative_change
          << ",\"ordinary_quadrature_order\":"
          << ordinary_quadrature_order
          << ",\"high_quadrature_order\":"
          << high_quadrature_order << '}';
}

class D1TeslaSolver : public TeslaSolver
{
public:
   using TeslaSolver::TeslaSolver;

   void Update()
   {
      const ParMesh *mesh = GetMagneticFieldSpace().GetParMesh();
      MFEM_VERIFY(mesh != nullptr && mesh->bdr_attributes.Max() >= 104,
                  "D1 mesh boundary attributes are incomplete");
      Array<int> marker = OuterOnlyMarker(*mesh);
      SetZeroTangentialBoundaryMarker(marker);
      TeslaSolver::Update();
   }

   void Solve()
   {
      TeslaSolver::Solve();

      const ParGridFunction &h = GetMagneticField();
      const ParGridFunction &b = GetMagneticFluxDensity();
      const ParGridFunction &stored_bd = GetMagneticFieldDual();
      const ParGridFunction &source_dual = GetSourceDual();
      const ParGridFunction &clean_source = GetCurrentDensity();
      ParBilinearForm &mass = GetMagneticFieldMassForm();
      ParMixedBilinearForm &mixed = GetMagneticFluxToFieldForm();
      ParFiniteElementSpace &h_space =
         const_cast<ParFiniteElementSpace &>(*h.ParFESpace());
      ParFiniteElementSpace &b_space =
         const_cast<ParFiniteElementSpace &>(*b.ParFESpace());

      ParGridFunction recomputed_bd(&h_space);
      recomputed_bd = 0.0;
      mixed.Mult(b, recomputed_bd);
      ParGridFunction dual_delta(&h_space);
      dual_delta = recomputed_bd;
      dual_delta -= stored_bd;
      const ResidualAudit stored_rhs = TrueDofResidual(mass, h, stored_bd);
      const ResidualAudit recomputed_rhs =
         TrueDofResidual(mass, h, recomputed_bd);

      ParDiscreteCurlOperator discrete_curl(&h_space, &b_space);
      discrete_curl.Assemble();
      discrete_curl.Finalize();
      ParGridFunction curl_h(&b_space);
      discrete_curl.Mult(h, curl_h);
      const FluxRepeat source =
         RepeatedBoundaryFlux(b_space, curl_h, source_attribute);
      FluxRepeat disks[3];
      for (int i = 0; i < 3; ++i)
      {
         disks[i] = RepeatedBoundaryFlux(
            b_space, b, disk_attributes[i]);
      }

      const Array<int> &essential = GetEssentialBoundaryMarker();
      const Array<int> &zero_tangential = GetZeroTangentialBoundaryMarker();
      MFEM_VERIFY(essential.Size() >= 104 &&
                  zero_tangential.Size() == essential.Size() &&
                  essential[0] == 1 && zero_tangential[0] == 1,
                  "outer essential marker changed");
      for (int i = 1; i < essential.Size(); ++i)
      {
         MFEM_VERIFY(essential[i] == 0 && zero_tangential[i] == 0,
                     "internal observer became a zero-A boundary");
      }
      ParMesh &mesh = *h_space.GetParMesh();
      const real_t clean_weak_divergence =
         WeakDivergenceOuterOnly(mesh, clean_source, 1);
      const real_t source_compatibility =
         SourceCompatibilityOuterOnly(mesh, source_dual, 1);

      const char *output_environment = std::getenv("MFEM_V8_D1_OUTPUT");
      MFEM_VERIFY(output_environment != nullptr,
                  "D1 producer output environment is missing");
      const std::filesystem::path output_path(output_environment);
      MFEM_VERIFY(output_path.filename() == "producer-observables.json",
                  "D1 producer output filename is not frozen");
      std::ofstream output(output_path);
      MFEM_VERIFY(output.good(), "could not open D1 producer output");
      output << std::setprecision(17);
      output << "{\"schema_version\":"
                "\"mfem-annular-v8-d1-producer/v0\","
                "\"measurement_boundary\":"
                "\"immediately-after-TeslaSolver-Solve-before-serialization\","
                "\"mpi_ranks\":1,\"spaces\":{";
      output << "\"h_fec\":\"" << h_space.FEColl()->Name()
             << "\",\"b_fec\":\"" << b_space.FEColl()->Name()
             << "\",\"h_order\":" << h_space.GetFE(0)->GetOrder()
             << ",\"b_order\":" << b_space.GetFE(0)->GetOrder()
             << ",\"h_global_true_vsize\":" << h_space.GlobalTrueVSize()
             << ",\"b_global_true_vsize\":" << b_space.GlobalTrueVSize()
             << "},\"essential_boundary_marker\":[";
      for (int i = 0; i < essential.Size(); ++i)
      {
         if (i > 0) { output << ','; }
         output << essential[i];
      }
      output << "],\"zero_tangential_boundary_marker\":[";
      for (int i = 0; i < zero_tangential.Size(); ++i)
      {
         if (i > 0) { output << ','; }
         output << zero_tangential[i];
      }
      output << "],\"outer_essential_true_dofs\":"
             << GetEssentialTrueDofs().Size()
             << ",\"h_recovery\":{"
                "\"stored_tesla_dual_residual\":";
      WriteResidual(output, stored_rhs);
      output << ",\"mixed_recomputed_dual_residual\":";
      WriteResidual(output, recomputed_rhs);
      const real_t stored_dual_norm = stored_bd.Norml2();
      output << ",\"stored_vs_recomputed_dual\":{"
                "\"stored_dual_local_l2\":" << stored_dual_norm
             << ",\"difference_local_l2\":" << dual_delta.Norml2()
             << ",\"relative_difference\":"
             << dual_delta.Norml2() /
                std::max(stored_dual_norm,
                         std::numeric_limits<real_t>::min()) << "}},";
      output << "\"source_riesz\":{"
                "\"iterations\":" << GetSourceRieszIterations()
             << ",\"final_relative_residual\":"
             << GetSourceRieszFinalResidual() << "},";
      output << "\"outer_only_algebraic_diagnostics\":{"
                "\"clean_source_weak_divergence_relative\":"
             << clean_weak_divergence
             << ",\"source_gradient_compatibility_relative\":"
             << source_compatibility << "},";
      output << "\"source_cross_section\":{"
                "\"attribute\":101,\"positive_normal\":[0,1,0],"
                "\"flux_unit\":\"A\",\"discrete_field\":"
                "\"MFEM discrete curl(H) in Raviart-Thomas H(div)\","
                "\"flux\":";
      WriteFlux(output, source);
      output << "},\"observation_disks\":[";
      const real_t z_values[] = {0.0, 0.1, 0.2};
      for (int i = 0; i < 3; ++i)
      {
         if (i > 0) { output << ','; }
         output << "{\"attribute\":" << disk_attributes[i]
                << ",\"z_m\":" << z_values[i]
                << ",\"positive_normal\":[0,0,1],"
                   "\"flux_unit\":\"Wb\",\"discrete_field\":"
                   "\"Tesla B in Raviart-Thomas H(div)\",\"flux\":";
         WriteFlux(output, disks[i]);
         output << '}';
      }
      output << "],\"operations\":{"
                "\"producer_solve\":true,"
                "\"additional_h_recovery_solve\":false,"
                "\"discrete_curl_operator\":true,"
                "\"boundary_linear_forms_assembled\":true,"
                "\"outer_only_diagnostic_forms_assembled\":true,"
                "\"serialization_before_measurement\":false,"
                "\"rescaling\":false}}\n";
   }
};

} // namespace

// Reuse the frozen v6 producer without editing its model, source, solver,
// field recovery, diagnostics, or serialization path.
#define TeslaSolver D1TeslaSolver
#include "/tmp/annular_loop_adapter.cpp"
