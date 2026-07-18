// One-rank parallel/serial replay discriminator for retained SaveAsOne H/B.
// Read-only: no field recovery solve, curl-curl solve, mesh generation,
// projection, coefficient reordering, rescaling, or acceptance operation.

#include "mfem.hpp"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <string>

using namespace mfem;

namespace
{

constexpr real_t mu0 = 1.2566370614359173e-6;

struct ResidualAudit
{
   real_t mass_times_h_norm;
   real_t rhs_norm;
   real_t residual_norm;
   real_t relative_residual;
};

struct TransferAudit
{
   int serial_h_vsize;
   int serial_b_vsize;
   int parallel_h_vsize;
   int parallel_b_vsize;
   int parallel_h_true_vsize;
   int parallel_b_true_vsize;
   HYPRE_BigInt parallel_h_global_true_vsize;
   HYPRE_BigInt parallel_b_global_true_vsize;
   int roundtrip_h_vsize;
   int roundtrip_b_vsize;
   real_t h_roundtrip_delta_norm;
   real_t h_roundtrip_relative_delta;
   real_t b_roundtrip_delta_norm;
   real_t b_roundtrip_relative_delta;
};

GridFunction LoadGridFunction(Mesh &mesh, const std::filesystem::path &path)
{
   std::ifstream input(path);
   MFEM_VERIFY(input.good(), "could not open GridFunction");
   return GridFunction(&mesh, input);
}

ResidualAudit SerialReplay(Mesh &mesh, GridFunction &h, GridFunction &b,
                           int &order, int &order_w, int &integration_order)
{
   FiniteElementSpace *h_space = h.FESpace();
   FiniteElementSpace *b_space = b.FESpace();
   order = h_space->GetFE(0)->GetOrder();
   MFEM_VERIFY(order == b_space->GetFE(0)->GetOrder(),
               "serial H/B finite-element orders differ");
   order_w = mesh.GetTypicalElementTransformation()->OrderW();
   integration_order = order_w + 2 * order;
   const IntegrationRule *ir = &IntRules.Get(
      mesh.GetTypicalElementGeometry(), integration_order);
   BilinearForm mass(h_space);
   auto *mass_integrator = new VectorFEMassIntegrator;
   mass_integrator->SetIntRule(ir);
   mass.AddDomainIntegrator(mass_integrator);
   mass.Assemble();
   mass.Finalize();
   ConstantCoefficient inverse_mu(1.0 / mu0);
   MixedBilinearForm mixed(b_space, h_space);
   auto *mixed_integrator = new VectorFEMassIntegrator(inverse_mu);
   mixed_integrator->SetIntRule(ir);
   mixed.AddDomainIntegrator(mixed_integrator);
   mixed.Assemble();
   mixed.Finalize();
   Vector mass_times_h(h.Size());
   Vector rhs(h.Size());
   mass.Mult(h, mass_times_h);
   mixed.Mult(b, rhs);
   Vector residual(mass_times_h);
   residual -= rhs;
   const real_t rhs_norm = rhs.Norml2();
   return {mass_times_h.Norml2(), rhs_norm, residual.Norml2(),
           residual.Norml2() /
           std::max(rhs_norm, std::numeric_limits<real_t>::min())};
}

ResidualAudit ParallelReplay(ParMesh &mesh,
                             ParGridFunction &h,
                             ParGridFunction &b,
                             int &order,
                             int &order_w,
                             int &integration_order)
{
   ParFiniteElementSpace *h_space = h.ParFESpace();
   ParFiniteElementSpace *b_space = b.ParFESpace();
   order = h_space->GetFE(0)->GetOrder();
   MFEM_VERIFY(order == b_space->GetFE(0)->GetOrder(),
               "parallel H/B finite-element orders differ");
   order_w = mesh.GetTypicalElementTransformation()->OrderW();
   integration_order = order_w + 2 * order;
   const IntegrationRule *ir = &IntRules.Get(
      mesh.GetTypicalElementGeometry(), integration_order);
   ParBilinearForm mass(h_space);
   auto *mass_integrator = new VectorFEMassIntegrator;
   mass_integrator->SetIntRule(ir);
   mass.AddDomainIntegrator(mass_integrator);
   mass.Assemble();
   mass.Finalize();
   ConstantCoefficient inverse_mu(1.0 / mu0);
   ParMixedBilinearForm mixed(b_space, h_space);
   auto *mixed_integrator = new VectorFEMassIntegrator(inverse_mu);
   mixed_integrator->SetIntRule(ir);
   mixed.AddDomainIntegrator(mixed_integrator);
   mixed.Assemble();
   mixed.Finalize();
   ParGridFunction b_dual(h_space);
   b_dual = 0.0;
   mixed.Mult(b, b_dual);

   Array<int> empty_essential_true_dofs;
   HypreParMatrix true_mass;
   Vector stored_h_true;
   Vector b_dual_true;
   mass.FormLinearSystem(empty_essential_true_dofs, h, b_dual,
                         true_mass, stored_h_true, b_dual_true, 1);
   Vector mass_times_h_true(b_dual_true.Size());
   true_mass.Mult(stored_h_true, mass_times_h_true);
   Vector residual(mass_times_h_true);
   residual -= b_dual_true;
   const real_t rhs_norm = b_dual_true.Norml2();
   return {mass_times_h_true.Norml2(), rhs_norm, residual.Norml2(),
           residual.Norml2() /
           std::max(rhs_norm, std::numeric_limits<real_t>::min())};
}

real_t Relative(real_t value, real_t reference)
{
   return std::abs(value - reference) /
          std::max(std::abs(reference), std::numeric_limits<real_t>::min());
}

void Run(const std::filesystem::path &mesh_path,
         const std::filesystem::path &h_path,
         const std::filesystem::path &b_path,
         const std::filesystem::path &output_path,
         const std::string &artifact_id)
{
   std::ifstream mesh_input(mesh_path);
   MFEM_VERIFY(mesh_input.good(), "could not open mesh");
   Mesh serial_mesh(mesh_input, 1, 1);
   GridFunction serial_h = LoadGridFunction(serial_mesh, h_path);
   GridFunction serial_b = LoadGridFunction(serial_mesh, b_path);
   ParMesh parallel_mesh(MPI_COMM_WORLD, serial_mesh);

   // Supported MFEM global-GridFunction constructor. At one rank the global
   // SaveAsOne data is used directly; no project-owned coefficient reorder.
   ParGridFunction parallel_h(&parallel_mesh, &serial_h);
   ParGridFunction parallel_b(&parallel_mesh, &serial_b);

   Mesh roundtrip_mesh = parallel_mesh.GetSerialMesh(0);
   GridFunction roundtrip_h =
      parallel_h.GetSerialGridFunction(0, roundtrip_mesh);
   GridFunction roundtrip_b =
      parallel_b.GetSerialGridFunction(0, roundtrip_mesh);
   MFEM_VERIFY(roundtrip_h.Size() == serial_h.Size() &&
               roundtrip_b.Size() == serial_b.Size(),
               "MFEM serial/parallel round-trip vector sizes differ");
   Vector h_delta(roundtrip_h);
   h_delta -= serial_h;
   Vector b_delta(roundtrip_b);
   b_delta -= serial_b;
   TransferAudit transfer = {
      serial_h.Size(),
      serial_b.Size(),
      parallel_h.Size(),
      parallel_b.Size(),
      parallel_h.ParFESpace()->GetTrueVSize(),
      parallel_b.ParFESpace()->GetTrueVSize(),
      parallel_h.ParFESpace()->GlobalTrueVSize(),
      parallel_b.ParFESpace()->GlobalTrueVSize(),
      roundtrip_h.Size(),
      roundtrip_b.Size(),
      h_delta.Norml2(),
      h_delta.Norml2() /
      std::max(serial_h.Norml2(), std::numeric_limits<real_t>::min()),
      b_delta.Norml2(),
      b_delta.Norml2() /
      std::max(serial_b.Norml2(), std::numeric_limits<real_t>::min())
   };

   int serial_order;
   int serial_order_w;
   int serial_integration_order;
   const ResidualAudit serial = SerialReplay(
      serial_mesh, serial_h, serial_b,
      serial_order, serial_order_w, serial_integration_order);
   int parallel_order;
   int parallel_order_w;
   int parallel_integration_order;
   const ResidualAudit parallel = ParallelReplay(
      parallel_mesh, parallel_h, parallel_b,
      parallel_order, parallel_order_w, parallel_integration_order);
   MFEM_VERIFY(serial_order == parallel_order &&
               serial_order_w == parallel_order_w &&
               serial_integration_order == parallel_integration_order,
               "serial/parallel quadrature policy differs");

   std::ofstream output(output_path);
   MFEM_VERIFY(output.good(), "could not open parallel discriminator output");
   output << std::setprecision(17);
   output << "{\"schema_version\":\"mfem-annular-v7-d0-v2-native/v0\",";
   output << "\"mode\":\"d0-exact-algebra-read-only\",\"artifact_id\":\""
          << artifact_id << "\",\"assembly\":{";
   output << "\"system\":\"M_H H = M_HDiv_to_HCurl(mu^-1) B\",";
   output << "\"h_space\":\"Nedelec H(curl)\",";
   output << "\"b_space\":\"Raviart-Thomas H(div)\",";
   output << "\"order\":" << parallel_order << ",\"geometry\":\""
          << Geometry::Name[parallel_mesh.GetTypicalElementGeometry()] << "\",";
   output << "\"order_w\":" << parallel_order_w
          << ",\"integration_order\":" << parallel_integration_order << ',';
   output << "\"mass_integrator\":\"VectorFEMassIntegrator\",";
   output << "\"mixed_integrator\":\"VectorFEMassIntegrator(mu^-1)\",";
   output << "\"trial_dofs\":" << parallel_b.Size()
          << ",\"test_dofs\":" << parallel_h.Size()
          << ",\"true_system_size\":"
          << parallel_h.ParFESpace()->GetTrueVSize()
          << ",\"inverse_permeability_per_h_m\":" << 1.0 / mu0 << "},";
   output << "\"h_recovery\":{\"residual_norm\":"
          << parallel.residual_norm << ",\"rhs_norm\":" << parallel.rhs_norm
          << ",\"mass_times_stored_h_norm\":" << parallel.mass_times_h_norm
          << ",\"denominator\":\"max(rhs_l2,min_positive_float64)\",";
   output << "\"relative_residual\":" << parallel.relative_residual << "},";
   output << "\"serial_replay\":{\"mass_times_stored_h_norm\":"
          << serial.mass_times_h_norm << ",\"rhs_norm\":" << serial.rhs_norm
          << ",\"residual_norm\":" << serial.residual_norm
          << ",\"relative_residual\":" << serial.relative_residual << "},";
   output << "\"parallel_reopen\":{\"mpi_ranks\":1,\"transfer_api\":"
             "\"ParGridFunction(ParMesh*,const GridFunction*,nullptr)\",";
   output << "\"h_serial_fec\":\""
          << serial_h.FESpace()->FEColl()->Name() << "\",\"b_serial_fec\":\""
          << serial_b.FESpace()->FEColl()->Name() << "\",\"h_parallel_fec\":\""
          << parallel_h.ParFESpace()->FEColl()->Name()
          << "\",\"b_parallel_fec\":\""
          << parallel_b.ParFESpace()->FEColl()->Name() << "\",";
   output << "\"serial_h_vsize\":" << transfer.serial_h_vsize
          << ",\"serial_b_vsize\":" << transfer.serial_b_vsize
          << ",\"parallel_h_vsize\":" << transfer.parallel_h_vsize
          << ",\"parallel_b_vsize\":" << transfer.parallel_b_vsize
          << ",\"parallel_h_true_vsize\":" << transfer.parallel_h_true_vsize
          << ",\"parallel_b_true_vsize\":" << transfer.parallel_b_true_vsize
          << ",\"parallel_h_global_true_vsize\":"
          << transfer.parallel_h_global_true_vsize
          << ",\"parallel_b_global_true_vsize\":"
          << transfer.parallel_b_global_true_vsize
          << ",\"roundtrip_h_vsize\":" << transfer.roundtrip_h_vsize
          << ",\"roundtrip_b_vsize\":" << transfer.roundtrip_b_vsize
          << ",\"h_roundtrip_delta_norm\":" << transfer.h_roundtrip_delta_norm
          << ",\"h_roundtrip_relative_delta\":"
          << transfer.h_roundtrip_relative_delta
          << ",\"b_roundtrip_delta_norm\":" << transfer.b_roundtrip_delta_norm
          << ",\"b_roundtrip_relative_delta\":"
          << transfer.b_roundtrip_relative_delta << "},";
   output << "\"serial_parallel_comparison\":{\"relative_residual_absolute_delta\":"
          << std::abs(serial.relative_residual - parallel.relative_residual)
          << ",\"relative_residual_relative_change\":"
          << Relative(parallel.relative_residual, serial.relative_residual)
          << "},\"operations\":{\"solve\":false,\"mesh_generation\":false,"
             "\"projection\":false,\"rescaling\":false}}\n";
}

} // namespace

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   const char *mode = "describe";
   const char *mesh_path = "";
   const char *h_path = "";
   const char *b_path = "";
   const char *output_path = "";
   const char *artifact_id = "fine";
   OptionsParser options(argc, argv);
   options.AddOption(&mode, "-mode", "--mode", "describe or d0-exact");
   options.AddOption(&mesh_path, "-m", "--mesh", "MFEM mesh path");
   options.AddOption(&h_path, "-h", "--h-grid-function", "MFEM H GridFunction");
   options.AddOption(&b_path, "-b", "--b-grid-function", "MFEM B GridFunction");
   options.AddOption(&output_path, "-o", "--output", "Native JSON output path");
   options.AddOption(&artifact_id, "-id", "--artifact-id", "fine or air-large");
   options.Parse();
   if (!options.Good()) { options.PrintUsage(std::cerr); return 2; }
   const std::string selected_mode(mode);
   if (selected_mode == "describe")
   {
      std::cout << "{\"adapter_contract\":"
                   "\"mfem-annular-v7-d0-v2-parallel/r2\",";
      std::cout << "\"mfem_version\":\"" << MFEM_VERSION_STRING << "\",";
      std::cout << "\"scalar\":\"float64\",\"solve_capability\":false,";
      std::cout << "\"mesh_generation_capability\":false,";
      std::cout << "\"projection_capability\":false,";
      std::cout << "\"rescaling_capability\":false}\n";
      return 0;
   }
   MFEM_VERIFY(selected_mode == "d0-exact", "mode must be describe or d0-exact");
   MFEM_VERIFY(std::filesystem::is_regular_file(mesh_path), "mesh is missing");
   MFEM_VERIFY(std::filesystem::is_regular_file(h_path), "H is missing");
   MFEM_VERIFY(std::filesystem::is_regular_file(b_path), "B is missing");
   const std::string id(artifact_id);
   MFEM_VERIFY(id == "fine" || id == "air-large", "invalid artifact id");
   Run(mesh_path, h_path, b_path, output_path, id);
   return 0;
}
