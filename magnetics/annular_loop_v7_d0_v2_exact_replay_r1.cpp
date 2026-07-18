// Read-only exact Tesla H-recovery algebra replay, revision r1.
//
// Revision r0 correctly assembled Tesla's two forms but used the default
// FormLinearSystem initial-guess policy to evaluate an already stored H field;
// that policy zeroed unconstrained entries. This revision evaluates M_H*H
// directly against the exact mixed-form RHS. It performs no linear solve.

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

GridFunction LoadGridFunction(Mesh &mesh, const std::filesystem::path &path)
{
   std::ifstream input(path);
   MFEM_VERIFY(input.good(), "could not open GridFunction");
   return GridFunction(&mesh, input);
}

void RunExactReplay(const std::filesystem::path &mesh_path,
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
   FiniteElementSpace *h_space = h.FESpace();
   FiniteElementSpace *b_space = b.FESpace();
   MFEM_VERIFY(h_space != nullptr && b_space != nullptr,
               "H and B must own finite-element spaces");
   MFEM_VERIFY(h_space->GetMesh() == &mesh && b_space->GetMesh() == &mesh,
               "H and B must use the reopened mesh");
   MFEM_VERIFY(h.VectorDim() == 3 && b.VectorDim() == 3,
               "H and B must be three-component fields");
   MFEM_VERIFY(mesh.GetNE() > 0, "mesh must contain elements");

   const int order = h_space->GetFE(0)->GetOrder();
   MFEM_VERIFY(order == b_space->GetFE(0)->GetOrder(),
               "H(curl) and H(div) orders differ");
   const int order_w =
      mesh.GetTypicalElementTransformation()->OrderW();
   const int integration_order = order_w + 2 * order;
   const Geometry::Type geometry = mesh.GetTypicalElementGeometry();
   const IntegrationRule *integration_rule =
      &IntRules.Get(geometry, integration_order);

   BilinearForm h_curl_mass(h_space);
   auto *mass_integrator = new VectorFEMassIntegrator;
   mass_integrator->SetIntRule(integration_rule);
   h_curl_mass.AddDomainIntegrator(mass_integrator);
   h_curl_mass.Assemble();
   h_curl_mass.Finalize();

   ConstantCoefficient inverse_mu(1.0 / mu0);
   MixedBilinearForm h_div_h_curl_mu_inv(b_space, h_space);
   auto *mixed_integrator = new VectorFEMassIntegrator(inverse_mu);
   mixed_integrator->SetIntRule(integration_rule);
   h_div_h_curl_mu_inv.AddDomainIntegrator(mixed_integrator);
   h_div_h_curl_mu_inv.Assemble();
   h_div_h_curl_mu_inv.Finalize();

   Vector mass_times_stored_h(h.Size());
   Vector b_dual(h.Size());
   h_curl_mass.Mult(h, mass_times_stored_h);
   h_div_h_curl_mu_inv.Mult(b, b_dual);
   Vector residual(mass_times_stored_h);
   residual -= b_dual;
   const real_t residual_norm = residual.Norml2();
   const real_t rhs_norm = b_dual.Norml2();
   const real_t mass_times_h_norm = mass_times_stored_h.Norml2();
   const real_t denominator =
      std::max(rhs_norm, std::numeric_limits<real_t>::min());
   const real_t relative_residual = residual_norm / denominator;

   std::ofstream output(output_path);
   MFEM_VERIFY(output.good(), "could not open D0 v2 r1 output");
   output << std::setprecision(17);
   output << "{\"schema_version\":\"mfem-annular-v7-d0-v2-native/v0\",";
   output << "\"mode\":\"d0-exact-algebra-read-only\",\"artifact_id\":\""
          << artifact_id << "\",\"assembly\":{";
   output << "\"system\":\"M_H H = M_HDiv_to_HCurl(mu^-1) B\",";
   output << "\"h_space\":\"Nedelec H(curl)\",";
   output << "\"b_space\":\"Raviart-Thomas H(div)\",";
   output << "\"order\":" << order << ",\"geometry\":\""
          << Geometry::Name[geometry] << "\",\"order_w\":" << order_w
          << ",\"integration_order\":" << integration_order << ',';
   output << "\"mass_integrator\":\"VectorFEMassIntegrator\",";
   output << "\"mixed_integrator\":\"VectorFEMassIntegrator(mu^-1)\",";
   output << "\"trial_dofs\":" << b.Size() << ",\"test_dofs\":"
          << h.Size() << ",\"true_system_size\":" << h.Size()
          << ",\"inverse_permeability_per_h_m\":" << 1.0 / mu0 << "},";
   output << "\"h_recovery\":{";
   output << "\"residual_norm\":" << residual_norm
          << ",\"rhs_norm\":" << rhs_norm
          << ",\"mass_times_stored_h_norm\":" << mass_times_h_norm
          << ",\"denominator\":\"max(rhs_l2,min_positive_float64)\",";
   output << "\"relative_residual\":" << relative_residual << "},";
   output << "\"operations\":{\"solve\":false,\"mesh_generation\":false,"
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
   options.AddOption(&mode, "-mode", "--mode", "describe or d0-exact");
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
      std::cout << "{\"adapter_contract\":"
                   "\"mfem-annular-v7-d0-v2-exact-replay/r1\",";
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
   MFEM_VERIFY(std::string(output_path).size() > 0, "output path is required");
   const std::string id(artifact_id);
   MFEM_VERIFY(id == "fine" || id == "air-large",
               "D0 v2 artifact id must be fine or air-large");
   RunExactReplay(mesh_path, h_path, b_path, output_path, id);
   return 0;
}
