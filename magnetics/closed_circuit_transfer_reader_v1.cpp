// Read-only MFEM 4.9 reader/API preflight for the immutable closed-circuit
// mesh seam. This binary loads the exact Gmsh MSH 2.2 artifact, audits material
// and named-face ownership, and instantiates only the declared RT/L2 spaces.
// It creates no submesh, GridFunction, form, matrix, operator, or solve.

#include "mfem.hpp"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace mfem;

namespace
{

const std::set<int> expected_volume_attributes = {
   1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 100
};

const std::map<int, std::set<int>> expected_interface_owners = {
   {201, {1, 2}}, {202, {2, 3}}, {203, {3, 4}}, {204, {4, 5}},
   {205, {5, 6}}, {206, {6, 7}}, {207, {7, 8}}, {208, {8, 9}},
   {209, {9, 10}}, {210, {10, 11}}, {211, {11, 12}}, {212, {1, 12}}
};

struct BoundaryAudit
{
   int attribute = 0;
   int element_count = 0;
   int one_owner_count = 0;
   int two_owner_count = 0;
   int unexpected_owner_count = 0;
   std::set<int> owner_attributes;
};

std::map<int, int> AttributeCounts(const Mesh &mesh, bool boundary)
{
   std::map<int, int> counts;
   const int count = boundary ? mesh.GetNBE() : mesh.GetNE();
   for (int index = 0; index < count; ++index)
   {
      const int attribute = boundary ? mesh.GetBdrAttribute(index)
                                     : mesh.GetAttribute(index);
      ++counts[attribute];
   }
   return counts;
}

std::set<int> Keys(const std::map<int, int> &values)
{
   std::set<int> result;
   for (const auto &[key, value] : values)
   {
      (void)value;
      result.insert(key);
   }
   return result;
}

std::set<int> ExpectedOwners(const int attribute)
{
   const auto interface = expected_interface_owners.find(attribute);
   if (interface != expected_interface_owners.end()) { return interface->second; }
   if (attribute == 301) { return expected_volume_attributes; }
   if (attribute == 302) { return {100}; }
   return {};
}

BoundaryAudit AuditBoundaryAttribute(Mesh &mesh, const int attribute)
{
   BoundaryAudit audit;
   audit.attribute = attribute;
   const std::set<int> expected = ExpectedOwners(attribute);
   for (int boundary = 0; boundary < mesh.GetNBE(); ++boundary)
   {
      if (mesh.GetBdrAttribute(boundary) != attribute) { continue; }
      ++audit.element_count;
      const int face = mesh.GetBdrElementFaceIndex(boundary);
      MFEM_VERIFY(face >= 0 && face < mesh.GetNumFaces(),
                  "boundary element has no parent face");
      int first = -1;
      int second = -1;
      mesh.GetFaceElements(face, &first, &second);
      MFEM_VERIFY(first >= 0, "named face has no first volume owner");
      const int first_attribute = mesh.GetAttribute(first);
      audit.owner_attributes.insert(first_attribute);
      if (second >= 0)
      {
         ++audit.two_owner_count;
         const int second_attribute = mesh.GetAttribute(second);
         audit.owner_attributes.insert(second_attribute);
         const std::set<int> observed = {first_attribute, second_attribute};
         if (attribute >= 201 && attribute <= 212 && observed != expected)
         {
            ++audit.unexpected_owner_count;
         }
         if (attribute == 301 &&
             (observed.count(100) != 1 || observed.size() != 2))
         {
            ++audit.unexpected_owner_count;
         }
      }
      else
      {
         ++audit.one_owner_count;
         if (attribute != 302 || first_attribute != 100)
         {
            ++audit.unexpected_owner_count;
         }
      }
   }
   return audit;
}

void WriteIntegerMap(std::ostream &output, const std::map<int, int> &values)
{
   output << '{';
   int index = 0;
   for (const auto &[key, value] : values)
   {
      if (index++ > 0) { output << ','; }
      output << '"' << key << "\":" << value;
   }
   output << '}';
}

void WriteIntegerSet(std::ostream &output, const std::set<int> &values)
{
   output << '[';
   int index = 0;
   for (const int value : values)
   {
      if (index++ > 0) { output << ','; }
      output << value;
   }
   output << ']';
}

void WriteBoundaryAudit(std::ostream &output, const BoundaryAudit &audit)
{
   output << "{\"attribute\":" << audit.attribute
          << ",\"element_count\":" << audit.element_count
          << ",\"one_owner_count\":" << audit.one_owner_count
          << ",\"two_owner_count\":" << audit.two_owner_count
          << ",\"unexpected_owner_count\":" << audit.unexpected_owner_count
          << ",\"owner_attributes\":";
   WriteIntegerSet(output, audit.owner_attributes);
   output << '}';
}

int RunReader(const char *mesh_path)
{
   std::ifstream input(mesh_path);
   MFEM_VERIFY(input.good(), "could not open closed-circuit Gmsh mesh");
   Mesh serial_mesh(input, 1, 1);
   MFEM_VERIFY(serial_mesh.Dimension() == 3 &&
               serial_mesh.SpaceDimension() == 3,
               "closed-circuit mesh must be Cartesian 3D");
   const std::map<int, int> volume_counts =
      AttributeCounts(serial_mesh, false);
   const std::map<int, int> boundary_counts =
      AttributeCounts(serial_mesh, true);
   const std::set<int> expected_boundary_attributes = {
      201, 202, 203, 204, 205, 206, 207,
      208, 209, 210, 211, 212, 301, 302
   };
   MFEM_VERIFY(Keys(volume_counts) == expected_volume_attributes,
               "exact thirteen volume attributes were not preserved");
   MFEM_VERIFY(Keys(boundary_counts) == expected_boundary_attributes,
               "exact fourteen named-face attributes were not preserved");

   std::vector<BoundaryAudit> boundary_audits;
   for (const int attribute : expected_boundary_attributes)
   {
      boundary_audits.push_back(
         AuditBoundaryAttribute(serial_mesh, attribute));
   }

   ParMesh parallel_mesh(MPI_COMM_WORLD, serial_mesh);
   parallel_mesh.Finalize(true);
   RT_FECollection current_collection(1, parallel_mesh.Dimension());
   L2_FECollection multiplier_collection(1, parallel_mesh.Dimension());
   ParFiniteElementSpace current_space(&parallel_mesh, &current_collection);
   ParFiniteElementSpace multiplier_space(&parallel_mesh,
                                           &multiplier_collection);

   if (!Mpi::Root()) { return 0; }
   std::cout << "{\"schema_version\":"
                "\"mfem-current-transfer-reader-api/v1\","
             << "\"mode\":\"reader-api-preflight-only\","
             << "\"mfem_version\":\"" << MFEM_VERSION_STRING << "\","
             << "\"mpi_ranks\":" << Mpi::WorldSize() << ',';
   std::cout << "\"mesh\":{\"dimension\":" << serial_mesh.Dimension()
             << ",\"space_dimension\":" << serial_mesh.SpaceDimension()
             << ",\"vertices\":" << serial_mesh.GetNV()
             << ",\"elements\":" << serial_mesh.GetNE()
             << ",\"faces\":" << serial_mesh.GetNumFaces()
             << ",\"boundary_elements\":" << serial_mesh.GetNBE()
             << ",\"volume_attribute_counts\":";
   WriteIntegerMap(std::cout, volume_counts);
   std::cout << ",\"boundary_attribute_counts\":";
   WriteIntegerMap(std::cout, boundary_counts);
   std::cout << "},\"named_faces\":[";
   for (int index = 0; index < static_cast<int>(boundary_audits.size()); ++index)
   {
      if (index > 0) { std::cout << ','; }
      WriteBoundaryAudit(std::cout, boundary_audits[index]);
   }
   std::cout << "],\"finite_element_api\":{"
                "\"current_family\":\"Raviart-Thomas\","
                "\"current_order\":1,\"current_true_dofs\":"
             << current_space.GlobalTrueVSize() << ','
             << "\"multiplier_family\":\"discontinuous-L2\","
                "\"multiplier_order\":1,\"multiplier_true_dofs\":"
             << multiplier_space.GlobalTrueVSize() << "},"
             << "\"operations\":{\"mesh_load\":true,"
                "\"parallel_mesh_wrap\":true,"
                "\"finite_element_spaces\":true,\"submesh\":false,"
                "\"grid_function\":false,\"form\":false,"
                "\"matrix\":false,\"operator\":false,"
                "\"assembly\":false,\"solve\":false}}\n";
   return 0;
}

} // namespace

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   Hypre::Init();
   const char *mode = "describe";
   const char *mesh_path = "";
   OptionsParser options(argc, argv);
   options.AddOption(&mode, "-mode", "--mode", "describe or reader-api");
   options.AddOption(&mesh_path, "-m", "--mesh", "Exact Gmsh MSH 2.2 mesh");
   options.Parse();
   if (!options.Good())
   {
      if (Mpi::Root()) { options.PrintUsage(std::cerr); }
      return 2;
   }
   MFEM_VERIFY(Mpi::WorldSize() == 1,
               "reader/API preflight requires exactly one MPI rank");
   const std::string selected_mode(mode);
   if (selected_mode == "describe")
   {
      if (Mpi::Root())
      {
         std::cout << "{\"adapter_contract\":"
                      "\"mfem-current-transfer-reader-api/v1\","
                   << "\"mfem_version\":\"" << MFEM_VERSION_STRING << "\","
                   << "\"mesh_load_capability\":true,"
                      "\"finite_element_space_capability\":true,"
                      "\"submesh_capability\":false,"
                      "\"grid_function_capability\":false,"
                      "\"form_capability\":false,"
                      "\"matrix_capability\":false,"
                      "\"assembly_capability\":false,"
                      "\"solve_capability\":false}\n";
      }
      return 0;
   }
   MFEM_VERIFY(selected_mode == "reader-api",
               "mode must be describe or reader-api");
   MFEM_VERIFY(std::string(mesh_path).size() > 0, "mesh path is required");
   return RunReader(mesh_path);
}
