// No-solve MFEM 4.9 production-mesh and compatible-space preflight.

#include "mfem.hpp"
#include "pfem_extras.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>

using namespace mfem;

namespace
{

struct SurfaceAudit
{
   int count = 0;
   int one_owner_count = 0;
   int two_owner_count = 0;
   real_t area = 0.0;
   real_t signed_area = 0.0;
   real_t minimum_normal_dot = std::numeric_limits<real_t>::infinity();
};

void TriangleAreaVector(const Mesh &mesh, int boundary, Vector &area_vector,
                        Vector &centroid)
{
   Array<int> vertices;
   mesh.GetBdrElementVertices(boundary, vertices);
   MFEM_VERIFY(vertices.Size() == 3, "D1 boundary element is not a triangle");
   const real_t *p0 = mesh.GetVertex(vertices[0]);
   const real_t *p1 = mesh.GetVertex(vertices[1]);
   const real_t *p2 = mesh.GetVertex(vertices[2]);
   area_vector.SetSize(3);
   area_vector(0) = 0.5 * ((p1[1] - p0[1]) * (p2[2] - p0[2]) -
                           (p1[2] - p0[2]) * (p2[1] - p0[1]));
   area_vector(1) = 0.5 * ((p1[2] - p0[2]) * (p2[0] - p0[0]) -
                           (p1[0] - p0[0]) * (p2[2] - p0[2]));
   area_vector(2) = 0.5 * ((p1[0] - p0[0]) * (p2[1] - p0[1]) -
                           (p1[1] - p0[1]) * (p2[0] - p0[0]));
   centroid.SetSize(3);
   for (int coordinate = 0; coordinate < 3; ++coordinate)
   {
      centroid(coordinate) =
         (p0[coordinate] + p1[coordinate] + p2[coordinate]) / 3.0;
   }
}

} // namespace

int main(int argc, char *argv[])
{
   Mpi::Init(argc, argv);
   MFEM_VERIFY(Mpi::WorldSize() == 1, "D1 preflight requires one MPI rank");
   const char *mesh_path = "";
   const char *output_path = "";
   OptionsParser options(argc, argv);
   options.AddOption(&mesh_path, "-m", "--mesh", "Production Gmsh mesh");
   options.AddOption(&output_path, "-o", "--output", "Preflight JSON");
   options.Parse();
   if (!options.Good())
   {
      if (Mpi::Root()) { options.PrintUsage(std::cerr); }
      return 2;
   }
   MFEM_VERIFY(std::filesystem::is_regular_file(mesh_path), "mesh is missing");
   MFEM_VERIFY(std::string(output_path).size() > 0, "output is required");

   Mesh serial_mesh(mesh_path, 1, 1);
   serial_mesh.EnsureNCMesh();
   const int maximum_attribute = serial_mesh.bdr_attributes.Max();
   MFEM_VERIFY(maximum_attribute == 104,
               "production boundary attribute maximum changed");
   SurfaceAudit surfaces[105];
   int volume_counts[3] = {0, 0, 0};
   real_t volume_m3[3] = {0.0, 0.0, 0.0};
   for (int element = 0; element < serial_mesh.GetNE(); ++element)
   {
      const int attribute = serial_mesh.GetAttribute(element);
      MFEM_VERIFY(attribute == 1 || attribute == 2,
                  "production volume attribute inventory changed");
      ++volume_counts[attribute];
      volume_m3[attribute] += serial_mesh.GetElementVolume(element);
   }
   MFEM_VERIFY(volume_counts[1] == 110812 && volume_counts[2] == 91967,
               "production volume counts changed");
   const real_t analytic_source_volume =
      std::acos(-1.0) * (0.3 * 0.3 - 0.2 * 0.2) * 0.1;
   const real_t polygonal_source_volume =
      48.0 * std::sin(2.0 * std::acos(-1.0) / 96.0) *
      (0.3 * 0.3 - 0.2 * 0.2) * 0.1;
   MFEM_VERIFY(std::abs(volume_m3[2] - polygonal_source_volume) <=
                  1.0e-12 * polygonal_source_volume,
               "production source volume changed");
   real_t outer_maximum_radius_error = 0.0;
   real_t source_maximum_geometry_error = 0.0;
   real_t disk_maximum_geometry_error[3] = {0.0, 0.0, 0.0};
   for (int boundary = 0; boundary < serial_mesh.GetNBE(); ++boundary)
   {
      const int attribute = serial_mesh.GetBdrAttribute(boundary);
      MFEM_VERIFY(attribute == 1 ||
                  (attribute >= 101 && attribute <= 104),
                  "boundary attribute is out of range");
      SurfaceAudit &surface = surfaces[attribute];
      ++surface.count;
      const int face = serial_mesh.GetBdrElementFaceIndex(boundary);
      int element1 = -1;
      int element2 = -1;
      serial_mesh.GetFaceElements(face, &element1, &element2);
      MFEM_VERIFY(element1 >= 0, "boundary element has no first owner");
      if (element2 >= 0) { ++surface.two_owner_count; }
      else { ++surface.one_owner_count; }
      const int owner1_attribute = serial_mesh.GetAttribute(element1);
      const int owner2_attribute =
         element2 >= 0 ? serial_mesh.GetAttribute(element2) : -1;
      Vector area_vector;
      Vector centroid;
      TriangleAreaVector(serial_mesh, boundary, area_vector, centroid);
      const real_t triangle_area = area_vector.Norml2();
      MFEM_VERIFY(triangle_area > 0.0, "degenerate boundary triangle");
      surface.area += triangle_area;
      if (attribute == 1)
      {
         MFEM_VERIFY(element2 < 0 && owner1_attribute == 1,
                     "Outer owner identity changed");
         const real_t outward_dot = area_vector * centroid;
         surface.minimum_normal_dot =
            std::min(surface.minimum_normal_dot, outward_dot);
         MFEM_VERIFY(outward_dot > 0.0, "Outer orientation changed");
         Array<int> vertices;
         serial_mesh.GetBdrElementVertices(boundary, vertices);
         for (int vertex : vertices)
         {
            const real_t *point = serial_mesh.GetVertex(vertex);
            outer_maximum_radius_error = std::max(
               outer_maximum_radius_error,
               std::abs(std::sqrt(point[0] * point[0] +
                                  point[1] * point[1] +
                                  point[2] * point[2]) - 1.6));
         }
      }
      else
      {
         const int expected_owner_attribute = attribute == 101 ? 2 : 1;
         MFEM_VERIFY(element2 >= 0 &&
                     owner1_attribute == expected_owner_attribute &&
                     owner2_attribute == expected_owner_attribute,
                     "embedded surface owner regions changed");
         const int axis = attribute == 101 ? 1 : 2;
         const real_t signed_area = area_vector(axis);
         surface.signed_area += signed_area;
         surface.minimum_normal_dot =
            std::min(surface.minimum_normal_dot, signed_area);
         MFEM_VERIFY(signed_area > 0.0,
                     "embedded surface orientation changed");
         Array<int> vertices;
         serial_mesh.GetBdrElementVertices(boundary, vertices);
         for (int vertex : vertices)
         {
            const real_t *point = serial_mesh.GetVertex(vertex);
            if (attribute == 101)
            {
               const real_t geometry_error = std::max({
                  std::abs(point[1]),
                  std::max(0.2 - point[0], point[0] - 0.3),
                  std::max(-0.05 - point[2], point[2] - 0.05)});
               source_maximum_geometry_error = std::max(
                  source_maximum_geometry_error, geometry_error);
            }
            else
            {
               const int disk = attribute - 102;
               const real_t expected_z[] = {0.0, 0.1, 0.2};
               const real_t radius = std::hypot(point[0], point[1]);
               const real_t geometry_error = std::max(
                  std::abs(point[2] - expected_z[disk]),
                  std::max(0.0, radius - 0.01));
               disk_maximum_geometry_error[disk] = std::max(
                  disk_maximum_geometry_error[disk], geometry_error);
            }
         }
      }
   }
   MFEM_VERIFY(surfaces[1].count == 7754 &&
               surfaces[1].one_owner_count == 7754 &&
               surfaces[1].two_owner_count == 0 &&
               outer_maximum_radius_error <= 1.0e-12,
               "outer boundary inventory changed");
   const int embedded_attributes[] = {101, 102, 103, 104};
   const int embedded_counts[] = {3710, 244, 244, 244};
   for (int i = 0; i < 4; ++i)
   {
      const SurfaceAudit &surface = surfaces[embedded_attributes[i]];
      MFEM_VERIFY(surface.count == embedded_counts[i] &&
                  surface.two_owner_count == embedded_counts[i] &&
                  surface.one_owner_count == 0,
                  "embedded boundary ownership changed");
   }
   MFEM_VERIFY(source_maximum_geometry_error <= 1.0e-12 &&
               std::abs(surfaces[101].area - 0.01) <= 1.0e-14,
               "source cross-section geometry changed");
   const real_t polygonal_disk_area = 0.0003139350203046867;
   for (int disk = 0; disk < 3; ++disk)
   {
      MFEM_VERIFY(disk_maximum_geometry_error[disk] <= 1.0e-12 &&
                  std::abs(surfaces[102 + disk].area -
                           polygonal_disk_area) <= 1.0e-15,
                  "observation disk geometry changed");
   }

   ParMesh parallel_mesh(MPI_COMM_WORLD, serial_mesh);
   parallel_mesh.Finalize(true);
   common::ND_ParFESpace hcurl(
      &parallel_mesh, 1, parallel_mesh.Dimension());
   common::RT_ParFESpace hdiv(
      &parallel_mesh, 1, parallel_mesh.Dimension());
   common::H1_ParFESpace h1(
      &parallel_mesh, 1, parallel_mesh.Dimension());
   Array<int> essential(maximum_attribute);
   essential = 0;
   essential[0] = 1;
   Array<int> essential_true_dofs;
   hcurl.GetEssentialTrueDofs(essential, essential_true_dofs);
   MFEM_VERIFY(std::string(h1.FEColl()->Name()) == "H1_3D_P1" &&
               std::string(hcurl.FEColl()->Name()) == "ND_3D_P1" &&
               std::string(hdiv.FEColl()->Name()) == "RT_3D_P0",
               "compatible-space collection names changed");
   MFEM_VERIFY(h1.GlobalTrueVSize() == 35727 &&
               hcurl.GlobalTrueVSize() == 242382 &&
               hdiv.GlobalTrueVSize() == 409435 &&
               essential_true_dofs.Size() == 11631,
               "compatible-space true-DOF inventory changed");

   std::ofstream output(output_path);
   MFEM_VERIFY(output.good(), "could not open preflight output");
   output << std::setprecision(17);
   output << "{\"schema_version\":"
             "\"mfem-annular-v8-d1-mesh-preflight/v0\","
             "\"mfem_version\":\"" << MFEM_VERSION_STRING
          << "\",\"mpi_ranks\":1,\"mesh\":{"
             "\"vertices\":" << serial_mesh.GetNV()
          << ",\"tetrahedra\":" << serial_mesh.GetNE()
          << ",\"boundary_elements\":" << serial_mesh.GetNBE()
          << ",\"boundary_attribute_max\":" << maximum_attribute
          << ",\"volume_attribute_counts\":{\"1\":" << volume_counts[1]
          << ",\"2\":" << volume_counts[2] << "}"
          << ",\"volume_m3\":{\"1\":" << volume_m3[1]
          << ",\"2\":" << volume_m3[2] << "}"
          << ",\"analytic_curved_source_volume_m3\":"
          << analytic_source_volume
          << ",\"declared_polygonal_source_volume_m3\":"
          << polygonal_source_volume
          << ",\"curved_source_volume_relative_deficit\":"
          << (analytic_source_volume - volume_m3[2]) /
                analytic_source_volume
          << ",\"attribute_counts\":{"
             "\"1\":" << surfaces[1].count
          << ",\"101\":" << surfaces[101].count
          << ",\"102\":" << surfaces[102].count
          << ",\"103\":" << surfaces[103].count
          << ",\"104\":" << surfaces[104].count
          << "},\"embedded_two_owner_counts\":{"
             "\"101\":" << surfaces[101].two_owner_count
          << ",\"102\":" << surfaces[102].two_owner_count
          << ",\"103\":" << surfaces[103].two_owner_count
          << ",\"104\":" << surfaces[104].two_owner_count << "},"
             "\"surface_areas_m2\":{\"1\":" << surfaces[1].area
          << ",\"101\":" << surfaces[101].area
          << ",\"102\":" << surfaces[102].area
          << ",\"103\":" << surfaces[103].area
          << ",\"104\":" << surfaces[104].area << "},"
             "\"signed_embedded_areas_m2\":{"
             "\"101\":" << surfaces[101].signed_area
          << ",\"102\":" << surfaces[102].signed_area
          << ",\"103\":" << surfaces[103].signed_area
          << ",\"104\":" << surfaces[104].signed_area << "},"
             "\"minimum_normal_dot\":{\"1\":"
          << surfaces[1].minimum_normal_dot
          << ",\"101\":" << surfaces[101].minimum_normal_dot
          << ",\"102\":" << surfaces[102].minimum_normal_dot
          << ",\"103\":" << surfaces[103].minimum_normal_dot
          << ",\"104\":" << surfaces[104].minimum_normal_dot << "},"
             "\"outer_maximum_radius_error_m\":"
          << outer_maximum_radius_error
          << ",\"source_maximum_geometry_error_m\":"
          << source_maximum_geometry_error
          << ",\"disk_maximum_geometry_errors_m\":["
          << disk_maximum_geometry_error[0] << ','
          << disk_maximum_geometry_error[1] << ','
          << disk_maximum_geometry_error[2] << "]},";
   output << "\"spaces\":{"
             "\"h1_fec\":\"" << h1.FEColl()->Name()
          << "\",\"hcurl_fec\":\"" << hcurl.FEColl()->Name()
          << "\",\"hdiv_fec\":\"" << hdiv.FEColl()->Name()
          << "\",\"h1_global_true_dofs\":" << h1.GlobalTrueVSize()
          << ",\"hcurl_global_true_dofs\":" << hcurl.GlobalTrueVSize()
          << ",\"hdiv_global_true_dofs\":" << hdiv.GlobalTrueVSize()
          << ",\"outer_essential_true_dofs\":"
          << essential_true_dofs.Size() << "},";
   output << "\"operations\":{"
             "\"production_mesh_loaded\":true,"
             "\"finite_element_spaces_created\":true,"
             "\"field_created\":false,\"form_created\":false,"
             "\"operator_created\":false,\"assembly_performed\":false,"
             "\"solve_performed\":false}}\n";
   return 0;
}
