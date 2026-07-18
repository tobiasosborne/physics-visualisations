// Compile-only MFEM 4.9 API contract for the future annular D1 producer-side
// observer. The frozen D1 run is not launched by this program.
//
// CompileOnlyD1Functional is deliberately never called. Compiling and linking
// it proves the exact parallel discrete-curl, boundary-flux linear-functional,
// integration-rule, marker, and GridFunction contraction signatures against
// the pinned MFEM build. Runtime describe mode constructs no mesh, field,
// finite-element space, linear form, operator, matrix, or solver.

#include "mfem.hpp"
#include "pfem_extras.hpp"

#include <iostream>

using namespace mfem;

void CompileOnlyD1Functional(ParFiniteElementSpace &hcurl_space,
                             ParFiniteElementSpace &hdiv_space,
                             const ParGridFunction &magnetic_field,
                             const ParGridFunction &magnetic_flux_density,
                             Array<int> &surface_marker,
                             const IntegrationRule &ordinary_rule,
                             const IntegrationRule &high_rule)
{
   common::ParDiscreteCurlOperator discrete_curl(&hcurl_space, &hdiv_space);
   ParGridFunction curl_h(&hdiv_space);
   discrete_curl.Mult(magnetic_field, curl_h);

   ConstantCoefficient one(1.0);
   ParLinearForm ordinary(&hdiv_space);
   auto *ordinary_integrator = new VectorFEBoundaryFluxLFIntegrator(one);
   ordinary_integrator->SetIntRule(&ordinary_rule);
   ordinary.AddBoundaryIntegrator(ordinary_integrator, surface_marker);
   ordinary.Assemble();

   ParLinearForm high(&hdiv_space);
   auto *high_integrator = new VectorFEBoundaryFluxLFIntegrator(one);
   high_integrator->SetIntRule(&high_rule);
   high.AddBoundaryIntegrator(high_integrator, surface_marker);
   high.Assemble();

   volatile real_t api_signature_sink = ordinary(magnetic_flux_density)
                                        + high(magnetic_flux_density)
                                        + ordinary(curl_h) + high(curl_h);
   (void)api_signature_sink;
}

Array<int> OuterOnlyEssentialMarker(const int maximum_boundary_attribute)
{
   MFEM_VERIFY(maximum_boundary_attribute >= 1,
               "Outer boundary attribute 1 must exist");
   Array<int> marker(maximum_boundary_attribute);
   marker = 0;
   marker[0] = 1;
   return marker;
}

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   if (Mpi::Root())
   {
      std::cout
         << "{\"adapter_contract\":\"mfem-annular-v8-d1-api/v0\","
         << "\"mfem_version\":\"" << MFEM_VERSION_STRING << "\","
         << "\"mpi_ranks\":" << Mpi::WorldSize() << ','
         << "\"compiled_apis\":{"
         << "\"parallel_discrete_curl_operator\":true,"
         << "\"parallel_linear_form\":true,"
         << "\"vector_fe_boundary_flux_integrator\":true,"
         << "\"explicit_integration_rule\":true,"
         << "\"exact_boundary_attribute_marker\":true,"
         << "\"outer_only_essential_marker\":true},"
         << "\"operations\":{"
         << "\"production_mesh_loaded\":false,"
         << "\"field_created\":false,"
         << "\"form_created\":false,"
         << "\"operator_created\":false,"
         << "\"assembly_performed\":false,"
         << "\"solve_performed\":false}}\n";
   }
   return Mpi::WorldSize() == 1 ? 0 : 2;
}
