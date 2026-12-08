#include "DetectorConstruction.hh"
#include "Config.hh"
#include "DetectorFrame.hh"

#include "G4Box.hh"
#include "G4Exception.hh"
#include "G4ExtrudedSolid.hh"
#include "G4GeomTools.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalConstants.hh"
#include "G4ProductionCuts.hh"
#include "G4Region.hh"
#include "G4RotationMatrix.hh"
#include "G4SystemOfUnits.hh"
#include "G4TessellatedSolid.hh"
#include "G4Transform3D.hh"
#include "G4TriangularFacet.hh"
#include "G4TwoVector.hh"
#include "G4VSolid.hh"
#include "G4VisAttributes.hh"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <sstream>
#include <vector>

namespace {
G4TessellatedSolid* ReadTMesh(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) G4Exception("ReadTMesh", "mesh001", FatalException,
                       ("cannot open " + path).c_str());
  char magic[8];
  in.read(magic, 8);
  if (std::memcmp(magic, "TMESH01", 7) != 0)
    G4Exception("ReadTMesh", "mesh002", FatalException, "not a TMESH01 file");
  std::uint64_t nv = 0, nt = 0;
  in.read(reinterpret_cast<char*>(&nv), 8);
  in.read(reinterpret_cast<char*>(&nt), 8);
  std::vector<double> v(3 * nv);
  std::vector<std::int32_t> t(3 * nt);
  in.read(reinterpret_cast<char*>(v.data()), 8 * v.size());
  in.read(reinterpret_cast<char*>(t.data()), 4 * t.size());
  if (!in) G4Exception("ReadTMesh", "mesh003", FatalException, "truncated mesh");

  auto* solid = new G4TessellatedSolid("Terrain");
  auto P = [&](std::int32_t i) {
    return G4ThreeVector(v[3 * i], v[3 * i + 1], v[3 * i + 2]) * m;
  };
  for (std::uint64_t k = 0; k < nt; ++k) {
    solid->AddFacet(new G4TriangularFacet(P(t[3 * k]), P(t[3 * k + 1]),
                                          P(t[3 * k + 2]), ABSOLUTE));
  }
  solid->SetSolidClosed(true);    // also builds the facet voxelisation
  G4cout << "Terrain: " << nv << " vertices, " << nt << " facets from "
         << path << G4endl;
  return solid;
}

// ---- detector_bars.csv (one row per triangular bar). The corners are given
// in the *simulation* frame (X east, Y north, Z up, detector envelope centre
// at the origin) with the detector azimuth *and tilt* already applied
// (E07 Phase A); the bars are rotated into the detector frame here so they can
// be daughters of the rotated Detector envelope.
struct BarRow {
  int layer = 0, asic = 0, bar = 0, apexUp = 0;
  std::array<G4ThreeVector, 6> p;   // 0-2: one end, 3-5: other end
};

std::vector<std::string> SplitCsv(const std::string& line) {
  std::vector<std::string> f;
  std::string cur;
  for (char c : line) {
    if (c == ',') {
      f.push_back(cur);
      cur.clear();
    } else if (c != ' ' && c != '\r') {
      cur.push_back(c);
    }
  }
  f.push_back(cur);
  return f;
}

std::vector<BarRow> ReadBarCsv(const std::string& path,
                               const G4RotationMatrix& toDet) {
  std::ifstream in(path);
  if (!in) G4Exception("ReadBarCsv", "bars001", FatalException,
                       ("cannot open " + path).c_str());
  std::vector<BarRow> rows;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    if (line.rfind("layer", 0) == 0) continue;      // header
    const auto f = SplitCsv(line);
    if (f.size() < 26)
      G4Exception("ReadBarCsv", "bars002", FatalException,
                  "detector_bars.csv row with fewer than 26 fields");
    BarRow r;
    r.layer = std::stoi(f[0]);
    r.asic = std::stoi(f[1]);
    r.bar = std::stoi(f[3]);
    r.apexUp = std::stoi(f[4]);
    for (int i = 0; i < 6; ++i)
      r.p[i] = toDet * (G4ThreeVector(std::stod(f[8 + 3 * i]),
                                      std::stod(f[9 + 3 * i]),
                                      std::stod(f[10 + 3 * i])) * m);
    rows.push_back(r);
  }
  if (rows.empty())
    G4Exception("ReadBarCsv", "bars003", FatalException,
                "no bars in detector_bars.csv");
  G4cout << "Detector bars: " << rows.size() << " from " << path << G4endl;
  return rows;
}

// The bar solid is built from the detector parameters, exactly as g4check
// does (the cfg arithmetic is exact and adjacent bars share their slant
// faces without overlaps; the 1e-6 m rounding of detector_bars.csv produces
// a ~200 nm sliver that Geant4 reports as an overlap). The CSV corners are
// then validated against the built solids (CheckBarCsv).
}  // namespace

G4Material* DetectorConstruction::BuildRock() const {
  auto* nist = G4NistManager::Instance();
  const std::string kind = fCfg.GetString("rock_material");
  const double rho = fCfg.Get("rock_density") * g / cm3;
  if (kind == "air") return nist->FindOrBuildMaterial("G4_AIR");   // open sky
  G4Material* mat = nullptr;
  if (kind == "limestone") {
    mat = new G4Material("Limestone", rho, 3);
    mat->AddElement(nist->FindOrBuildElement("Ca"), 1);
    mat->AddElement(nist->FindOrBuildElement("C"), 1);
    mat->AddElement(nist->FindOrBuildElement("O"), 3);
  } else if (kind == "silica") {
    mat = new G4Material("Silica", rho, 2);
    mat->AddElement(nist->FindOrBuildElement("Si"), 1);
    mat->AddElement(nist->FindOrBuildElement("O"), 2);
  } else if (kind == "standard") {
    // Standard rock: Z = 11, A = 22 g/mole
    mat = new G4Material("StandardRock", 11., 22. * g / mole, rho);
  } else {
    G4Exception("DetectorConstruction", "mat001", FatalException,
                ("unknown rock_material " + kind).c_str());
  }
  return mat;
}

G4VPhysicalVolume* DetectorConstruction::Construct() {
  auto* nist = G4NistManager::Instance();
  auto* air = nist->FindOrBuildMaterial("G4_AIR");
  auto* scint = nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");
  auto* rock = BuildRock();
  G4cout << "Terrain material: " << rock->GetName() << ", density "
         << rock->GetDensity() / (g / cm3) << " g/cm3" << G4endl;

  // Material outside the rock (the world, i.e. the air/atmosphere above the
  // terrain). Default "air" reproduces E00/E01; "vacuum" (G4_Galactic)
  // removes the 368 m generation stand-off and its multiple scattering.
  const std::string outer = fCfg.Has("outside_air_material")
                                ? fCfg.GetString("outside_air_material")
                                : "air";
  G4Material* outside = nullptr;
  if (outer == "air" || outer == "G4_AIR") {
    outside = air;
  } else if (outer == "vacuum" || outer == "galactic" ||
             outer == "G4_Galactic") {
    outside = nist->FindOrBuildMaterial("G4_Galactic");
  } else {
    G4Exception("DetectorConstruction", "mat002", FatalException,
                ("outside_air_material must be air|vacuum, got " + outer).c_str());
  }
  G4cout << "Material outside the rock: " << outside->GetName() << G4endl;

  const double wh = fCfg.Get("world_half") * m;
  auto* worldS = new G4Box("World", wh, wh, wh);
  auto* worldL = new G4LogicalVolume(worldS, outside, "World");
  auto* worldP = new G4PVPlacement(nullptr, G4ThreeVector(), worldL, "World", nullptr,
                                   false, 0);

  const std::string mode =
      fCfg.Has("geometry_mode") ? fCfg.GetString("geometry_mode") : "legacy";
  if (mode == "legacy") {
    BuildLegacy(worldL, rock, scint);
  } else if (mode == "full") {
    BuildFull(worldL, rock, scint);
  } else {
    G4Exception("DetectorConstruction", "geom001", FatalException,
                ("unknown geometry_mode " + mode).c_str());
  }

  worldL->SetVisAttributes(G4VisAttributes::GetInvisible());
  return worldP;
}

void DetectorConstruction::BuildLegacy(G4LogicalVolume* worldL, G4Material* rock,
                                       G4Material* scint) {
  auto* air = G4NistManager::Instance()->FindOrBuildMaterial("G4_AIR");
  auto* terrS = ReadTMesh(fCfg.Resolve(fCfg.GetString("mesh")));
  auto* terrL = new G4LogicalVolume(terrS, rock, "Terrain");
  new G4PVPlacement(nullptr, G4ThreeVector(), terrL, "Terrain", worldL, false, 0, true);

  const double ch = fCfg.Get("cavity_half") * m;
  auto* cavS = new G4Box("Cavity", ch, ch, ch);
  auto* cavL = new G4LogicalVolume(cavS, air, "Cavity");
  new G4PVPlacement(nullptr, G4ThreeVector(), cavL, "Cavity", terrL, false, 0, true);

  // telescope: planes perpendicular to the axis, stacked along it
  const int n = static_cast<int>(fCfg.Get("n_planes"));
  const double size = fCfg.Get("plane_size") * m;
  const double thick = fCfg.Get("plane_thickness") * m;
  const double gap = fCfg.Get("plane_spacing") * m;
  const double zen = fCfg.Get("tel_zenith_deg") * deg;
  const double az = fCfg.Get("tel_azimuth_deg") * deg;
  // active rotation taking local +z to the axis; azimuth clockwise from +Y
  G4RotationMatrix rot;
  rot.rotateX(-zen);   // tilt +z towards +Y (north)
  rot.rotateZ(-az);    // then turn clockwise (north -> east)
  const G4ThreeVector axis = rot * G4ThreeVector(0, 0, 1);
  G4cout << "Telescope axis (E, N, Up): " << axis << G4endl;

  auto* plS = new G4Box("Plane", size / 2, size / 2, thick / 2);
  auto* plL = new G4LogicalVolume(plS, scint, "Plane");
  for (int i = 0; i < n; ++i) {
    // plane 0 is the lowest (furthest from the sky)
    const G4ThreeVector pos = axis * ((i - 0.5 * (n - 1)) * gap);
    new G4PVPlacement(G4Transform3D(rot, pos), plL, "Plane", cavL, false, i,
                      true);
  }

  terrL->SetVisAttributes(G4VisAttributes(G4Colour(0.7, 0.6, 0.4, 0.3)));
  cavL->SetVisAttributes(G4VisAttributes(G4Colour(0.3, 0.3, 1.0, 0.3)));
  plL->SetVisAttributes(G4VisAttributes(G4Colour(1.0, 0.2, 0.2)));
}

void DetectorConstruction::BuildFull(G4LogicalVolume* worldL, G4Material* rock,
                                     G4Material* scint) {
  auto* nist = G4NistManager::Instance();
  auto* air = nist->FindOrBuildMaterial("G4_AIR");

  auto* terrS = ReadTMesh(fCfg.Resolve(fCfg.GetString("mesh")));
  auto* terrL = new G4LogicalVolume(terrS, rock, "Terrain");
  new G4PVPlacement(nullptr, G4ThreeVector(), terrL, "Terrain", worldL, false, 0, true);

  // tunnel (air) carved out of the terrain, if enabled
  const std::string tun = fCfg.Has("tunnel") ? fCfg.GetString("tunnel") : "on";
  G4LogicalVolume* mother = terrL;
  G4LogicalVolume* tunL = nullptr;
  G4VSolid* tunS = nullptr;
  if (tun == "on") {
    tunS = ReadTMesh(fCfg.Resolve(fCfg.GetString("tunnel_mesh")));
    tunL = new G4LogicalVolume(tunS, air, "Tunnel");
    new G4PVPlacement(nullptr, G4ThreeVector(), tunL, "Tunnel", terrL, false, 0,
                      true);
    mother = tunL;
  } else if (tun != "off") {
    G4Exception("DetectorConstruction", "geom002", FatalException,
                ("tunnel must be on|off, got " + tun).c_str());
  }

    // optional air void: an axis-aligned or rotated box placed as a daughter
    // of the rock. Used by E02 (cube), E03/E05 (non-cubic, rotated). Absent /
    // void_shape=none leaves the E00/E01 geometry unchanged.
  const std::string vshape =
      fCfg.Has("void_shape") ? fCfg.GetString("void_shape") : "none";
  if (vshape != "none") {
    if (vshape != "box")
      G4Exception("DetectorConstruction", "void001", FatalException,
                  ("void_shape must be none|box, got " + vshape).c_str());
    // half sizes: void_size_xyz_m "sx sy sz" [m], or the cube void_size_m
    G4ThreeVector half;
    std::string sizeTxt;
    if (fCfg.Has("void_size_xyz_m")) {
      std::istringstream ss(fCfg.GetString("void_size_xyz_m"));
      double sx = 0, sy = 0, sz = 0;
      if (!(ss >> sx >> sy >> sz))
        G4Exception("DetectorConstruction", "void007", FatalException,
                    "void_size_xyz_m must be three numbers 'sx sy sz' [m]");
      half = G4ThreeVector(0.5 * sx, 0.5 * sy, 0.5 * sz) * m;
      std::ostringstream st;
      st << sx << " x " << sy << " x " << sz << " m";
      sizeTxt = st.str();
    } else {
      const double L = fCfg.Get("void_size_m") * m;
      half = G4ThreeVector(0.5 * L, 0.5 * L, 0.5 * L);
      std::ostringstream st;
      st << fCfg.Get("void_size_m") << " m cube";
      sizeTxt = st.str();
    }
    if (!(half.x() > 0 && half.y() > 0 && half.z() > 0))
      G4Exception("DetectorConstruction", "void008", FatalException,
                  "void sizes must all be positive");
    std::istringstream cs(fCfg.Has("void_center_m") ? fCfg.GetString("void_center_m")
                                                     : "");
    double cx = 0, cy = 0, cz = 0;
    if (!(cs >> cx >> cy >> cz))
      G4Exception("DetectorConstruction", "void002", FatalException,
                  "void_center_m must be three numbers 'x y z' [m]");
    // Orientation.  G4PVPlacement takes the *frame* rotation (world ->
    // local), so the box's world axes are the transpose of the matrix passed
    // in.  The historical yaw form below is kept exactly as it was (E02 cube:
    // bit-identical); its effective world orientation is Rz(+vrot).
    //  (a) void_rot_deg: yaw about the vertical (default = detector azimuth);
    //  (b) void_rot_xyz_deg "rx ry rz" [deg]: full Euler set, world axes:
    //      Rz(-rz) first (rz = bearing of the box's local +Y, clockwise from
    //      north, as det_azimuth_y_deg), then Ry(ry), then Rx(rx).
    //      Implemented as the frame rotation Rz(+rz) * Ry(-ry) * Rx(-rx).
    //      If both are given, the Euler set overrides void_rot_deg.
    double rx = 0, ry = 0;
    const double vrot = fCfg.Get("void_rot_deg", fCfg.Get("det_azimuth_y_deg"));
    double rz = vrot;
    G4RotationMatrix rv;                 // frame rotation (world -> box)
    if (fCfg.Has("void_rot_xyz_deg")) {
      std::istringstream rs(fCfg.GetString("void_rot_xyz_deg"));
      if (!(rs >> rx >> ry >> rz))
        G4Exception("DetectorConstruction", "void009", FatalException,
                    "void_rot_xyz_deg must be three numbers 'rx ry rz' [deg]");
      G4RotationMatrix mx, my, mz;
      mx.rotateX(-rx * deg);
      my.rotateY(-ry * deg);
      mz.rotateZ(rz * deg);
      rv = mz * my * mx;
    } else {
      rv.rotateZ(-vrot * deg);
    }
    const G4RotationMatrix world = rv.inverse();   // box frame -> world
    const std::string vmat =
        fCfg.Has("void_material") ? fCfg.GetString("void_material") : "G4_AIR";
    auto* vmatP = nist->FindOrBuildMaterial(vmat);
    if (!vmatP)
      G4Exception("DetectorConstruction", "void003", FatalException,
                  ("unknown void_material " + vmat).c_str());
    const G4ThreeVector vc(cx * m, cy * m, cz * m);

    // Cover: the 8 corners must be inside the terrain, outside the tunnel,
    // and at least 1 m from both surfaces.
    double minCover = 1e30;
    for (int sx = -1; sx <= 1; sx += 2)
      for (int sy = -1; sy <= 1; sy += 2)
        for (int sz = -1; sz <= 1; sz += 2) {
          const G4ThreeVector c =
              vc + world * G4ThreeVector(sx * half.x(), sy * half.y(),
                                         sz * half.z());
          if (!terrS->Inside(c))
            G4Exception("DetectorConstruction", "void004", FatalException,
                        "void corner is outside the rock");
          if (tunS && tunS->Inside(c))
            G4Exception("DetectorConstruction", "void005", FatalException,
                        "void corner is inside the tunnel");
          const double dRock = terrS->DistanceToOut(c);
          // TessellatedSolid::DistanceToIn(p) is voxel-based and unreliable
          // far from the surface; sample 26 directions (6 axes, 8 cube
          // corners, 12 edge midpoints) instead and take the smallest
          // distance to the tunnel along them (review r1 issue 6: the notes
          // claim 26; the old code used 14 + one toward the origin).
          double dTun = 1e30;
          if (tunS) {
            static const G4ThreeVector dirs[] = {
                {1, 0, 0},  {-1, 0, 0}, {0, 1, 0},  {0, -1, 0},
                {0, 0, 1},  {0, 0, -1},
                {1, 1, 1},  {1, 1, -1}, {1, -1, 1},  {1, -1, -1},
                {-1, 1, 1}, {-1, 1, -1}, {-1, -1, 1}, {-1, -1, -1},
                {1, 1, 0},  {1, -1, 0}, {-1, 1, 0},  {-1, -1, 0},
                {1, 0, 1},  {1, 0, -1}, {-1, 0, 1},  {-1, 0, -1},
                {0, 1, 1},  {0, 1, -1}, {0, -1, 1},  {0, -1, -1}};
            for (const auto& d : dirs)
              dTun = std::min(dTun, tunS->DistanceToIn(c, d.unit()));
          }
          minCover = std::min(minCover, std::min(dRock, dTun));
        }
    if (minCover < 1. * m)
      G4Exception("DetectorConstruction", "void006", FatalException,
                  "void does not have 1 m of rock cover");

    auto* vlog = new G4LogicalVolume(new G4Box("Void", half.x(), half.y(), half.z()),
                                     vmatP, "Void");
    auto* rvp = new G4RotationMatrix(rv);
    new G4PVPlacement(rvp, vc, vlog, "Void", terrL, false, 0, true);
    G4cout << "Void: box " << sizeTxt << " at (" << cx << ", " << cy << ", "
           << cz << ") m, rot " << vrot << " deg about Z, material "
           << vmatP->GetName() << ", min rock cover " << minCover / m
           << " m" << G4endl;
    if (rx != 0 || ry != 0)
      G4cout << "Void Euler rotation: rx " << rx << " ry " << ry << " rz "
             << rz << " deg (world Rz(-rz) Ry(ry) Rx(rx))" << G4endl;
    vlog->SetVisAttributes(G4VisAttributes(G4Colour(1.0, 0.4, 0.0, 0.5)));
  }

  // detector envelope (air box): +Y axis to det_azimuth_y_deg (clockwise
  // from north), then tilted about the detector X axis (E07 Phase A, 0 by
  // default); the bars are placed in this frame
  const G4ThreeVector eh(fCfg.Get("det_envelope_half_x") * m,
                         fCfg.Get("det_envelope_half_y") * m,
                         fCfg.Get("det_envelope_half_z") * m);
  auto* detL = new G4LogicalVolume(new G4Box("Detector", eh.x(), eh.y(), eh.z()),
                                   air, "Detector");
  const G4RotationMatrix rdet = DetectorRotation(fCfg);
  new G4PVPlacement(G4Transform3D(rdet, G4ThreeVector()), detL, "Detector",
                    mother, false, 0, true);
  const double detTilt = fCfg.Get("det_tilt_deg", 0.0);
  if (detTilt != 0.0)
    G4cout << "Detector tilt: " << detTilt << " deg towards "
           << (fCfg.Get("det_tilt_dir", 1.0) >= 0 ? "+Y" : "-Y")
           << " (about the detector X axis)" << G4endl;

  // 92 triangular bars: parametric construction (identical to g4check) with
  // the exact corners of detector_bars.csv validated afterwards.
  const std::string barsFile =
      fCfg.Resolve(fCfg.Has("det_bars_file") ? fCfg.GetString("det_bars_file")
                                             : "detector_bars.csv");
  const auto rows = ReadBarCsv(barsFile, rdet.inverse());
  const int nl = static_cast<int>(fCfg.Get("det_n_layers"));
  const int nb = static_cast<int>(fCfg.Get("det_n_bars"));
  if (static_cast<int>(rows.size()) != nl * nb)
    G4Exception("DetectorConstruction", "geom003", FatalException,
                "detector_bars.csv does not hold det_n_layers x det_n_bars bars");

  const double w = fCfg.Get("det_bar_width") * m;
  const double h = fCfg.Get("det_bar_height") * m;
  const double L = fCfg.Get("det_bar_length") * m;
  const std::string dirs = fCfg.GetString("det_layer_dirs");
  const G4ThreeVector off(fCfg.Get("det_origin_offset_x") * m,
                          fCfg.Get("det_origin_offset_y") * m,
                          fCfg.Get("det_origin_offset_z") * m);
  const double pitch = w / 2, along_c = (nb + 1) * pitch / 2;
  auto* visX = new G4VisAttributes(G4Colour(0.9, 0.15, 0.15));   // X layers
  auto* visY = new G4VisAttributes(G4Colour(0.15, 0.35, 0.95));  // Y layers
  for (int k = 0; k < nl; ++k) {
    const double z0 = fCfg.Get("det_layer_z_" + std::to_string(k)) * m;
    const bool isX = dirs[k] == 'X';
    const double du = isX ? off.x() : off.y(), dz = off.z();
    G4RotationMatrix r;            // local x -> across, y -> Z, z -> along
    r.rotateX(90 * deg);
    if (!isX) r.rotateZ(90 * deg);
    const G4ThreeVector pos = isX ? G4ThreeVector(0, along_c + off.y(), 0)
                                  : G4ThreeVector(along_c + off.x(), 0, 0);
    for (int b = 0; b < nb; ++b) {
      const double u0 = b * pitch + du, ua = (b + 1) * pitch + du, u1 = u0 + w;
      std::vector<G4TwoVector> poly =
          (b % 2 == 0) ? std::vector<G4TwoVector>{{u0, z0 + dz}, {ua, z0 + h + dz}, {u1, z0 + dz}}
                       : std::vector<G4TwoVector>{{u0, z0 + h + dz}, {u1, z0 + h + dz}, {ua, z0 + dz}};
      if (G4GeomTools::PolygonArea(poly) > 0) std::reverse(poly.begin(), poly.end());
      const G4String name = "Bar_L" + std::to_string(k) + "_B" + std::to_string(b);
      auto* barL = new G4LogicalVolume(
          new G4ExtrudedSolid(name, poly, L / 2, {0, 0}, 1, {0, 0}, 1), scint,
          "Bar");
      barL->SetVisAttributes(isX ? visX : visY);
      new G4PVPlacement(G4Transform3D(r, pos), barL, "Bar", detL, false,
                        100 * k + b, true);
    }
  }
  G4cout << "Detector region: " << nl << " layers x " << nb
         << " bars, tunnel " << tun << G4endl;

  double worst = 0;
  // validate the built bars against the exact CSV corners: the six corners
  // of every built bar (polygon x/y, +-L/2 along the extrusion) must
  // coincide with the six corners listed in detector_bars.csv
  std::vector<const BarRow*> rowOf(static_cast<size_t>(nl) * nb, nullptr);
  for (const auto& r : rows) rowOf[static_cast<size_t>(r.layer) * nb + r.bar] = &r;
  for (int k = 0; k < nl; ++k) {
    const double z0 = fCfg.Get("det_layer_z_" + std::to_string(k)) * m;
    const bool isX = dirs[k] == 'X';
    const double du = isX ? off.x() : off.y(), dz = off.z();
    G4RotationMatrix r;
    r.rotateX(90 * deg);
    if (!isX) r.rotateZ(90 * deg);
    const G4ThreeVector pos = isX ? G4ThreeVector(0, along_c + off.y(), 0)
                                  : G4ThreeVector(along_c + off.x(), 0, 0);
    for (int b = 0; b < nb; ++b) {
      const double u0 = b * pitch + du, ua = (b + 1) * pitch + du, u1 = u0 + w;
      std::vector<G4TwoVector> poly =
          (b % 2 == 0) ? std::vector<G4TwoVector>{{u0, z0 + dz}, {ua, z0 + h + dz}, {u1, z0 + dz}}
                       : std::vector<G4TwoVector>{{u0, z0 + h + dz}, {u1, z0 + h + dz}, {ua, z0 + dz}};
      const BarRow* row = rowOf[static_cast<size_t>(k) * nb + b];
      if (!row) continue;
      for (const auto& v : poly) {
        for (double sz : {-L / 2, L / 2}) {
          const G4ThreeVector w =
              r * G4ThreeVector(v.x(), v.y(), sz) + pos;
          double best = 1e30;
          for (const auto& cp : row->p) best = std::min(best, (w - cp).mag());
          worst = std::max(worst, best);
        }
      }
    }
  }
  G4cout << "detector_bars.csv vs built bars: max corner deviation "
         << worst / m * 1e6 << " um" << G4endl;
  if (worst > 1e-4 * m)
    G4Exception("DetectorConstruction", "geom005", FatalException,
                "built bars deviate from detector_bars.csv by more than 0.1 mm");

  // Detector G4Region with a fine production cut (0.1 mm default). Delta
  // rays created outside the envelope are still killed (StackingAction).
  auto* reg = new G4Region("Detector");
  reg->AddRootLogicalVolume(detL);
  auto* cuts = new G4ProductionCuts();
  cuts->SetProductionCut(fCfg.Get("det_cut_mm", 0.1) * mm);
  reg->SetProductionCuts(cuts);

  terrL->SetVisAttributes(G4VisAttributes(G4Colour(0.7, 0.6, 0.4, 0.3)));
  if (tunL) tunL->SetVisAttributes(G4VisAttributes(G4Colour(0.2, 0.4, 1.0, 0.6)));
  detL->SetVisAttributes(G4VisAttributes(G4Colour(0.2, 1.0, 0.2, 0.3)));
}
