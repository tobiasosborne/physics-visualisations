// Read-only MFEM 4.9 mesh/topology API discriminator for the periodic
// straight-conductor v1 successor. This binary loads an existing Gmsh MSH 2.2
// mesh, audits its attributes and declared interior observation faces, applies
// MFEM's periodic vertex identification, and removes internal boundary
// elements. It creates no finite-element form or physical field.

#include "mfem.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace mfem;

namespace
{

constexpr real_t periodic_length = 0.4;
constexpr real_t coordinate_tolerance = 1.0e-12;

struct SurfaceDefinition
{
   const char *id;
   bool disk;
   real_t plane;
   real_t first;
   real_t second;
   real_t z_min;
   real_t z_max;
};

struct SurfaceAudit
{
   std::string id;
   int face_count = 0;
   int two_owner_count = 0;
   int same_attribute_owner_count = 0;
   int boundary_element_count = 0;
   std::set<int> owner_attributes;
};

const std::vector<SurfaceDefinition> surfaces = {
   {"current-inner-profile", true, -0.12, 0.075, 0.0, 0.0, 0.0},
   {"current-source-free-gap", true, -0.04, 0.15, 0.0, 0.0, 0.0},
   {"current-return-profile", true, 0.04, 0.25, 0.0, 0.0, 0.0},
   {"current-outside-return", true, 0.12, 0.35, 0.0, 0.0, 0.0},
   {"b-flux-inner-profile", false, 0.0, 0.04, 0.08, -0.05, 0.05},
   {"b-flux-source-free-gap", false, 0.0, 0.12, 0.18, -0.05, 0.05},
   {"b-flux-return-profile", false, 0.0, 0.22, 0.28, -0.05, 0.05},
   {"b-flux-outside-return", false, 0.0, 0.32, 0.38, -0.05, 0.05},
};

bool VertexOnSurface(const real_t *vertex, const SurfaceDefinition &surface)
{
   if (surface.disk)
   {
      return std::abs(vertex[2] - surface.plane) <= coordinate_tolerance &&
             vertex[0] * vertex[0] + vertex[1] * vertex[1] <=
                surface.first * surface.first + coordinate_tolerance;
   }
   return std::abs(vertex[1] - surface.plane) <= coordinate_tolerance &&
          vertex[0] >= surface.first - coordinate_tolerance &&
          vertex[0] <= surface.second + coordinate_tolerance &&
          vertex[2] >= surface.z_min - coordinate_tolerance &&
          vertex[2] <= surface.z_max + coordinate_tolerance;
}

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

std::set<int> BoundaryFaces(const Mesh &mesh)
{
   std::set<int> result;
   for (int index = 0; index < mesh.GetNBE(); ++index)
   {
      result.insert(mesh.GetBdrElementFaceIndex(index));
   }
   return result;
}

SurfaceAudit AuditSurface(Mesh &mesh, const SurfaceDefinition &definition)
{
   SurfaceAudit audit;
   audit.id = definition.id;
   const std::set<int> boundary_faces = BoundaryFaces(mesh);
   Array<int> vertices;
   for (int face = 0; face < mesh.GetNumFaces(); ++face)
   {
      mesh.GetFaceVertices(face, vertices);
      bool selected = vertices.Size() == 3;
      for (int local = 0; local < vertices.Size() && selected; ++local)
      {
         selected = VertexOnSurface(mesh.GetVertex(vertices[local]), definition);
      }
      if (!selected) { continue; }
      ++audit.face_count;
      if (boundary_faces.count(face) > 0) { ++audit.boundary_element_count; }
      int first = -1;
      int second = -1;
      mesh.GetFaceElements(face, &first, &second);
      if (first >= 0 && second >= 0)
      {
         ++audit.two_owner_count;
         const int first_attribute = mesh.GetAttribute(first);
         const int second_attribute = mesh.GetAttribute(second);
         audit.owner_attributes.insert(first_attribute);
         audit.owner_attributes.insert(second_attribute);
         if (first_attribute == second_attribute)
         {
            ++audit.same_attribute_owner_count;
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

void WriteMeshSummary(std::ostream &output, const Mesh &mesh)
{
   output << "{\"dimension\":" << mesh.Dimension()
          << ",\"space_dimension\":" << mesh.SpaceDimension()
          << ",\"vertices\":" << mesh.GetNV()
          << ",\"elements\":" << mesh.GetNE()
          << ",\"faces\":" << mesh.GetNumFaces()
          << ",\"boundary_elements\":" << mesh.GetNBE()
          << ",\"element_attribute_counts\":";
   WriteIntegerMap(output, AttributeCounts(mesh, false));
   output << ",\"boundary_attribute_counts\":";
   WriteIntegerMap(output, AttributeCounts(mesh, true));
   output << '}';
}

void WriteSurfaceAudit(std::ostream &output, const SurfaceAudit &audit)
{
   output << "{\"id\":\"" << audit.id << "\",\"face_count\":"
          << audit.face_count << ",\"two_owner_count\":"
          << audit.two_owner_count << ",\"same_attribute_owner_count\":"
          << audit.same_attribute_owner_count
          << ",\"boundary_element_count\":" << audit.boundary_element_count
          << ",\"owner_attributes\":";
   WriteIntegerSet(output, audit.owner_attributes);
   output << '}';
}

int RunProbe(const char *mesh_path)
{
   std::ifstream input(mesh_path);
   MFEM_VERIFY(input.good(), "could not open Gmsh mesh");
   Mesh mesh(input, 1, 1);
   MFEM_VERIFY(mesh.Dimension() == 3 && mesh.SpaceDimension() == 3,
               "mesh must be three-dimensional");
   MFEM_VERIFY(mesh.GetNE() > 0, "mesh must contain volume elements");

   std::vector<SurfaceAudit> observation_audits;
   observation_audits.reserve(surfaces.size());
   for (const auto &surface : surfaces)
   {
      observation_audits.push_back(AuditSurface(mesh, surface));
   }

   Vector translation({0.0, 0.0, periodic_length});
   const std::vector<Vector> translations = {translation};
   const std::vector<int> mapping =
      mesh.CreatePeriodicVertexMapping(translations);
   int identified_vertices = 0;
   for (int vertex = 0; vertex < static_cast<int>(mapping.size()); ++vertex)
   {
      if (mapping[vertex] != vertex) { ++identified_vertices; }
   }
   Mesh periodic = Mesh::MakePeriodic(mesh, mapping);

   std::ostringstream before_removal;
   WriteMeshSummary(before_removal, periodic);
   periodic.RemoveInternalBoundaries();

   std::cout << std::setprecision(17);
   std::cout << "{\"schema_version\":\"mfem-straight-conductor-mesh-api-probe/v0\",";
   std::cout << "\"mode\":\"read-only-mesh-api\",\"mfem_version\":\""
             << MFEM_VERSION_STRING << "\",\"raw_mesh\":";
   WriteMeshSummary(std::cout, mesh);
   std::cout << ",\"observation_surfaces\":[";
   for (int index = 0; index < static_cast<int>(observation_audits.size()); ++index)
   {
      if (index > 0) { std::cout << ','; }
      WriteSurfaceAudit(std::cout, observation_audits[index]);
   }
   std::cout << "],\"periodic_mapping\":{\"translation_m\":[0,0,"
             << periodic_length << "],\"input_vertex_count\":"
             << mapping.size() << ",\"identified_vertex_count\":"
             << identified_vertices << "},\"periodic_before_internal_removal\":"
             << before_removal.str() << ",\"periodic_after_internal_removal\":";
   WriteMeshSummary(std::cout, periodic);
   std::cout << ",\"operations\":{\"mesh_load\":true,"
                "\"create_periodic_vertex_mapping\":true,"
                "\"make_periodic\":true,"
                "\"remove_internal_boundaries\":true,"
                "\"finite_element_form\":false,\"field\":false,"
                "\"solve\":false}}\n";
   return 0;
}

} // namespace

int main(int argc, char *argv[])
{
   const char *mode = "describe";
   const char *mesh_path = "";
   OptionsParser options(argc, argv);
   options.AddOption(&mode, "-mode", "--mode", "describe or mesh-api");
   options.AddOption(&mesh_path, "-m", "--mesh", "Gmsh MSH 2.2 path");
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
                   "\"mfem-straight-conductor-mesh-api-probe/v0\","
                "\"mfem_version\":\"" << MFEM_VERSION_STRING << "\","
                "\"scalar\":\"float64\",\"mesh_load_capability\":true,"
                "\"periodic_topology_capability\":true,"
                "\"finite_element_form_capability\":false,"
                "\"field_capability\":false,\"solve_capability\":false}\n";
      return 0;
   }
   MFEM_VERIFY(selected_mode == "mesh-api", "mode must be describe or mesh-api");
   MFEM_VERIFY(std::string(mesh_path).size() > 0, "mesh path is required");
   return RunProbe(mesh_path);
}
