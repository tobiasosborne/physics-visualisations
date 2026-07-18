// Hash-distinct wrapper around the frozen annular-loop producer.
// It evaluates TeslaSolver's exact parallel true-DOF H-recovery residual
// immediately after Solve(), before the included thin adapter serializes any
// mesh or field. It performs no extra solve, projection, coefficient reorder,
// rescaling, mesh generation, or acceptance operation.

#include "tesla_solver.hpp"

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <string>

using namespace mfem;
using namespace mfem::electromagnetics;

namespace
{

struct ResidualAudit
{
   real_t mass_times_h_norm;
   real_t rhs_norm;
   real_t residual_norm;
   real_t relative_residual;
};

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

void WriteResidual(std::ostream &output, const ResidualAudit &audit)
{
   output << "{\"mass_times_stored_h_norm\":"
          << audit.mass_times_h_norm << ",\"rhs_norm\":" << audit.rhs_norm
          << ",\"residual_norm\":" << audit.residual_norm
          << ",\"denominator\":\"max(rhs_l2,min_positive_float64)\","
             "\"relative_residual\":" << audit.relative_residual << '}';
}

class ProducerAuditTeslaSolver : public TeslaSolver
{
public:
   using TeslaSolver::TeslaSolver;

   void Solve()
   {
      TeslaSolver::Solve();

      // This is the decisive measurement boundary: all references below are
      // Tesla-owned and no SaveAsOne/PrintAsOne operation has yet occurred.
      const ParGridFunction &h = GetMagneticField();
      const ParGridFunction &b = GetMagneticFluxDensity();
      const ParGridFunction &stored_bd = GetMagneticFieldDual();
      ParBilinearForm &mass = GetMagneticFieldMassForm();
      ParMixedBilinearForm &mixed = GetMagneticFluxToFieldForm();

      ParGridFunction recomputed_bd(h.ParFESpace());
      recomputed_bd = 0.0;
      mixed.Mult(b, recomputed_bd);
      ParGridFunction dual_delta(h.ParFESpace());
      dual_delta = recomputed_bd;
      dual_delta -= stored_bd;

      const ResidualAudit stored_rhs = TrueDofResidual(mass, h, stored_bd);
      const ResidualAudit recomputed_rhs =
         TrueDofResidual(mass, h, recomputed_bd);
      const real_t stored_dual_norm = stored_bd.Norml2();
      const real_t dual_delta_norm = dual_delta.Norml2();

      const char *artifact_environment =
         std::getenv("MFEM_PRODUCER_AUDIT_ARTIFACT_ID");
      MFEM_VERIFY(artifact_environment != nullptr,
                  "producer audit artifact id environment is missing");
      const std::string artifact_id(artifact_environment);
      MFEM_VERIFY(artifact_id == "fine" || artifact_id == "air-large",
                  "producer audit artifact id is invalid");
      const char *output_environment =
         std::getenv("MFEM_PRODUCER_AUDIT_OUTPUT");
      MFEM_VERIFY(output_environment != nullptr,
                  "producer audit output environment is missing");
      const std::filesystem::path output_path(output_environment);
      MFEM_VERIFY(output_path.filename() == "producer-audit.json",
                  "producer audit output filename is not frozen");
      std::ofstream output(output_path);
      MFEM_VERIFY(output.good(), "could not open producer audit output");
      output << std::setprecision(17);
      output << "{\"schema_version\":"
                "\"mfem-annular-v7-d0-v3-producer-audit/v0\","
                "\"artifact_id\":\"" << artifact_id << "\","
                "\"measurement_boundary\":"
                "\"immediately-after-TeslaSolver-Solve-before-serialization\","
                "\"mpi_ranks\":1,\"system\":"
                "\"M_H H = M_HDiv_to_HCurl(mu^-1) B\","
                "\"spaces\":{";
      output << "\"h_fec\":\"" << h.ParFESpace()->FEColl()->Name()
             << "\",\"b_fec\":\"" << b.ParFESpace()->FEColl()->Name()
             << "\",\"h_order\":" << h.ParFESpace()->GetFE(0)->GetOrder()
             << ",\"b_order\":" << b.ParFESpace()->GetFE(0)->GetOrder()
             << ",\"h_vsize\":" << h.Size()
             << ",\"b_vsize\":" << b.Size()
             << ",\"h_true_vsize\":"
             << h.ParFESpace()->GetTrueVSize()
             << ",\"b_true_vsize\":"
             << b.ParFESpace()->GetTrueVSize()
             << ",\"h_global_true_vsize\":"
             << h.ParFESpace()->GlobalTrueVSize()
             << ",\"b_global_true_vsize\":"
             << b.ParFESpace()->GlobalTrueVSize() << "},";
      output << "\"assembly\":{\"mass_form\":"
                "\"TeslaSolver::hCurlMass_\",\"mixed_form\":"
                "\"TeslaSolver::hDivHCurlMuInv_\",\"stored_rhs\":"
                "\"TeslaSolver::bd_\",\"true_dof_transform\":"
                "\"ParBilinearForm::FormLinearSystem(copy_interior=1)\"},";
      output << "\"stored_tesla_dual_residual\":";
      WriteResidual(output, stored_rhs);
      output << ",\"mixed_recomputed_dual_residual\":";
      WriteResidual(output, recomputed_rhs);
      output << ",\"stored_vs_recomputed_dual\":{"
                "\"stored_dual_local_l2\":" << stored_dual_norm
             << ",\"difference_local_l2\":" << dual_delta_norm
             << ",\"relative_difference\":"
             << dual_delta_norm /
                std::max(stored_dual_norm,
                         std::numeric_limits<real_t>::min()) << "},";
      output << "\"operations\":{\"producer_solve\":true,"
                "\"additional_h_recovery_solve\":false,"
                "\"serialization_before_measurement\":false,"
                "\"mesh_generation\":false,\"projection\":false,"
                "\"coefficient_reordering\":false,"
                "\"rescaling\":false}}\n";
   }
};

} // namespace

// Reuse the frozen producer without editing it. The sole substitution wraps
// its TeslaSolver object so the audit runs synchronously at Solve() return.
#define TeslaSolver ProducerAuditTeslaSolver
#include "/tmp/annular_loop_adapter.cpp"
