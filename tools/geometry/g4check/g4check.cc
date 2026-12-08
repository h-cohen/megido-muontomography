// g4check: load the geometry written by megiddo_geometry.py into Geant4,
// run the overlap checks and trace straight lines from the detector centre
// with the Geant4 navigator, writing the rock / tunnel / void length per
// direction so it can be compared with pathlength.npz.
//
// The world material honours `outside_air_material` (air|vacuum), as in sim/.
// With a void configured, a fan of rays through the void is traced
// automatically and each ray's void chord is compared with the analytic
// chord of the oriented box (review r1 issue 6: no single manual ray).
//
// usage: g4check out/terrain.cfg [rays.csv] [--vis] [--macro FILE]
//        [--ray theta_deg,phi_deg] [--rays-in FILE] [--no-void-fan]
//   --vis          interactive viewer (vis.mac)
//   --macro FILE   batch: run a vis macro (e.g. pictures.mac), with a GPS muon source
//   --rays-in FILE trace the theta_deg,phi_deg rows of FILE as well
//   --no-void-fan  do not trace the automatic through-void fan
#include "Config.hh"
#include "DetectorFrame.hh"

#include "FTFP_BERT.hh"
#include "G4Box.hh"
#include "G4Exception.hh"
#include "G4ExtrudedSolid.hh"
#include "G4GeneralParticleSource.hh"
#include "G4GeometryManager.hh"
#include "G4GeomTools.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4Navigator.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4TessellatedSolid.hh"
#include "G4TransportationManager.hh"
#include "G4TriangularFacet.hh"
#include "G4UIExecutive.hh"
#include "G4UImanager.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4VisAttributes.hh"
#include "G4VisExecutive.hh"

#include <array>
#include <algorithm>
#include <map>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <sstream>
#include <utility>
#include <vector>

namespace {
G4TessellatedSolid* ReadTMesh(const std::string& path, const G4String& name) {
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
  auto* solid = new G4TessellatedSolid(name);
  auto P = [&](std::int32_t i) {
    return G4ThreeVector(v[3 * i], v[3 * i + 1], v[3 * i + 2]) * m;
  };
  for (std::uint64_t k = 0; k < nt; ++k)
    solid->AddFacet(new G4TriangularFacet(P(t[3 * k]), P(t[3 * k + 1]),
                                          P(t[3 * k + 2]), ABSOLUTE));
  solid->SetSolidClosed(true);
  G4cout << name << ": " << nv << " vertices, " << nt << " facets from " << path
         << G4endl;
  return solid;
}

class Geometry : public G4VUserDetectorConstruction {
public:
  explicit Geometry(const Config& c);
  G4VPhysicalVolume* Construct() override;
  bool HasVoid() const { return fHasVoid; }
  const G4ThreeVector& VoidCentre() const { return fVoidC; }
  const G4RotationMatrix& VoidRotation() const { return fVoidR; }
  const G4ThreeVector& VoidHalf() const { return fVoidHalf; }
  // detector bars (E07): world corners of every placed bar + their index,
  // so main() can probe them with the navigator after Initialize()
  struct PlacedBar {
    int layer = 0, bar = 0;
    std::array<G4ThreeVector, 6> p;   // world, from the placement rotation
  };
  const std::vector<PlacedBar>& Bars() const { return fBars; }
private:
  const Config& fCfg;
  bool fHasVoid = false;
  G4ThreeVector fVoidC;
  G4RotationMatrix fVoidR;
  G4ThreeVector fVoidHalf;
  std::vector<PlacedBar> fBars;
};

Geometry::Geometry(const Config& c) : fCfg(c) {
  const std::string vshape =
      c.Has("void_shape") ? c.GetString("void_shape") : "none";
  if (vshape == "box") {
    fHasVoid = true;
    // half sizes: void_size_xyz_m "sx sy sz" or the cube void_size_m (E03)
    if (c.Has("void_size_xyz_m")) {
      std::istringstream ss(c.GetString("void_size_xyz_m"));
      double sx, sy, sz;
      if (!(ss >> sx >> sy >> sz))
        G4Exception("g4check", "void004", FatalException,
                    "void_size_xyz_m must be 'sx sy sz'");
      fVoidHalf = G4ThreeVector(0.5 * sx, 0.5 * sy, 0.5 * sz) * m;
    } else {
      fVoidHalf = G4ThreeVector(0.5 * c.Get("void_size_m") * m,
                                0.5 * c.Get("void_size_m") * m,
                                0.5 * c.Get("void_size_m") * m);
    }
    std::istringstream cs(c.GetString("void_center_m"));
    double x, y, z;
    if (!(cs >> x >> y >> z))
      G4Exception("g4check", "void001", FatalException,
                  "void_center_m must be 'x y z'");
    fVoidC = G4ThreeVector(x * m, y * m, z * m);
    // same two orientation forms as sim/src/DetectorConstruction.cc: the
    // G4PVPlacement rotation is the frame (world -> box) rotation
    if (c.Has("void_rot_xyz_deg")) {
      std::istringstream rs(c.GetString("void_rot_xyz_deg"));
      double rx, ry, rz;
      if (!(rs >> rx >> ry >> rz))
        G4Exception("g4check", "void005", FatalException,
                    "void_rot_xyz_deg must be 'rx ry rz'");
      G4RotationMatrix mx, my, mz;
      mx.rotateX(-rx * deg);
      my.rotateY(-ry * deg);
      mz.rotateZ(rz * deg);
      fVoidR = mz * my * mx;
    } else {
      fVoidR.rotateZ(-c.Get("void_rot_deg", c.Get("det_azimuth_y_deg")) * deg);
    }
  } else if (vshape != "none") {
    G4Exception("g4check", "void002", FatalException,
                "void_shape must be none|box");
  }
}

G4VPhysicalVolume* Geometry::Construct() {
  auto* nist = G4NistManager::Instance();
  auto* air = nist->FindOrBuildMaterial("G4_AIR");
  auto* scint = nist->FindOrBuildMaterial("G4_PLASTIC_SC_VINYLTOLUENE");
  auto* rock = new G4Material("Limestone", fCfg.Get("rock_density") * g / cm3, 3);
  rock->AddElement(nist->FindOrBuildElement("Ca"), 1);
  rock->AddElement(nist->FindOrBuildElement("C"), 1);
  rock->AddElement(nist->FindOrBuildElement("O"), 3);

  // honour outside_air_material exactly as sim/DetectorConstruction.cc does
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
    G4Exception("g4check", "mat001", FatalException,
                ("outside_air_material must be air|vacuum, got " + outer).c_str());
  }
  G4cout << "World material (outside the rock): " << outside->GetName() << G4endl;

  const double wh = fCfg.Get("world_half") * m;
  auto* worldL = new G4LogicalVolume(new G4Box("World", wh, wh, wh), outside, "World");
  auto* worldP = new G4PVPlacement(nullptr, {}, worldL, "World", nullptr, false, 0);

  auto* terrL = new G4LogicalVolume(
      ReadTMesh(fCfg.Resolve(fCfg.GetString("mesh")), "Terrain"), rock, "Terrain");
  new G4PVPlacement(nullptr, {}, terrL, "Terrain", worldL, false, 0, true);

  auto* tunL = new G4LogicalVolume(
      ReadTMesh(fCfg.Resolve(fCfg.GetString("tunnel_mesh")), "Tunnel"), air, "Tunnel");
  G4cout << "Tunnel inside Terrain:" << G4endl;
  new G4PVPlacement(nullptr, {}, tunL, "Tunnel", terrL, false, 0, true);

  // optional E02 air void, daughter of the rock (same construction as sim/)
  if (fHasVoid) {
    auto* vlog = new G4LogicalVolume(
        new G4Box("Void", fVoidHalf.x(), fVoidHalf.y(), fVoidHalf.z()), air,
        "Void");
    G4cout << "Void inside Terrain:" << G4endl;
    new G4PVPlacement(new G4RotationMatrix(fVoidR), fVoidC, vlog, "Void",
                      terrL, false, 0, true);
    G4cout << "Void: box " << (2.0 * fVoidHalf) / m << " m at " << fVoidC / m
           << " m" << G4endl;
  }

  // detector envelope: +Y axis to det_azimuth_y_deg (clockwise from north),
  // then det_tilt_deg about the detector X axis (E07 Phase A; default 0)
  const G4ThreeVector eh(fCfg.Get("det_envelope_half_x") * m,
                         fCfg.Get("det_envelope_half_y") * m,
                         fCfg.Get("det_envelope_half_z") * m);
  auto* detL = new G4LogicalVolume(new G4Box("Detector", eh.x(), eh.y(), eh.z()),
                                   air, "Detector");
  const G4RotationMatrix rdet = DetectorRotation(fCfg);
  G4cout << "Detector inside Tunnel:" << G4endl;
  new G4PVPlacement(G4Transform3D(rdet, G4ThreeVector()), detL, "Detector", tunL,
                    false, 0, true);
  if (fCfg.Get("det_tilt_deg", 0.0) != 0.0)
    G4cout << "Detector tilt: " << fCfg.Get("det_tilt_deg", 0.0) << " deg towards "
           << (fCfg.Get("det_tilt_dir", 1.0) >= 0 ? "+Y" : "-Y") << G4endl;

  // bars: triangle in (across, z) extruded along the bar; detector frame
  // origin = bottom-left of layer 0, shifted by det_origin_offset
  const double w = fCfg.Get("det_bar_width") * m, h = fCfg.Get("det_bar_height") * m,
               L = fCfg.Get("det_bar_length") * m;
  const int nb = static_cast<int>(fCfg.Get("det_n_bars"));
  const int nl = static_cast<int>(fCfg.Get("det_n_layers"));
  const std::string dirs = fCfg.GetString("det_layer_dirs");
  const G4ThreeVector off(fCfg.Get("det_origin_offset_x") * m,
                          fCfg.Get("det_origin_offset_y") * m,
                          fCfg.Get("det_origin_offset_z") * m);
  const double pitch = w / 2, along_c = (nb + 1) * pitch / 2;
  auto* visX = new G4VisAttributes(G4Colour(0.9, 0.15, 0.15));   // X layers red
  auto* visY = new G4VisAttributes(G4Colour(0.15, 0.35, 0.95));  // Y layers blue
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
      auto* barL = new G4LogicalVolume(new G4ExtrudedSolid(name, poly, L / 2,
                                                           {0, 0}, 1, {0, 0}, 1),
                                       scint, "Bar");
      barL->SetVisAttributes(isX ? visX : visY);
      new G4PVPlacement(G4Transform3D(r, pos), barL, "Bar", detL, false, 100 * k + b,
                        true);
      // world corners of this bar (envelope centre at the origin)
      PlacedBar pb;
      pb.layer = k;
      pb.bar = b;
      int c = 0;
      for (const auto& v : poly)
        for (double sz : {-L / 2, L / 2})
          pb.p[c++] = rdet * (r * G4ThreeVector(v.x(), v.y(), sz) + pos);
      fBars.push_back(pb);
    }
  }
  worldL->SetVisAttributes(G4VisAttributes::GetInvisible());
  terrL->SetVisAttributes(G4VisAttributes(G4Colour(0.7, 0.6, 0.4, 0.15)));
  tunL->SetVisAttributes(G4VisAttributes(G4Colour(0.2, 0.4, 1.0, 0.6)));
  detL->SetVisAttributes(G4VisAttributes(G4Colour(0.2, 1.0, 0.2, 0.3)));
  return worldP;
}
// muon source for pictures, configured with /gps/ commands in the macro
class Gun : public G4VUserPrimaryGeneratorAction {
public:
  Gun() : fGps(new G4GeneralParticleSource) {}
  ~Gun() override { delete fGps; }
  void GeneratePrimaries(G4Event* e) override { fGps->GeneratePrimaryVertex(e); }
private:
  G4GeneralParticleSource* fGps;
};
}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    G4cerr << "usage: g4check terrain.cfg [rays.csv] [--vis] [--macro FILE]" << G4endl;
    return 1;
  }
  Config cfg(argv[1]);
  std::string rays = "rays_g4.csv";
  std::string macro;
  bool vis = false;
  bool voidFan = true;
  std::string raysIn;
  std::vector<std::pair<double, double>> extraRays;   // theta, phi [deg]
  for (int i = 2; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "--vis") vis = true;
    else if (a == "--no-void-fan") voidFan = false;
    else if (a == "--macro" && i + 1 < argc) macro = argv[++i];
    else if (a == "--rays-in" && i + 1 < argc) raysIn = argv[++i];
    else if (a == "--ray" && i + 1 < argc) {
      std::istringstream is(argv[++i]);
      double th, ph;
      char comma;
      if (!(is >> th >> comma >> ph))
        G4Exception("g4check", "ray001", FatalException,
                    "--ray needs theta_deg,phi_deg");
      extraRays.emplace_back(th, ph);
    } else rays = a;
  }
  auto* geo = new Geometry(cfg);
  auto* rm = new G4RunManager;
  rm->SetUserInitialization(geo);
  rm->SetUserInitialization(new FTFP_BERT(0));
  rm->SetUserAction(new Gun);
  rm->Initialize();

  if (!macro.empty()) {
    auto* vm = new G4VisExecutive("warnings");
    vm->Initialize();
    G4UImanager::GetUIpointer()->ApplyCommand("/control/execute " + macro);
    delete vm;
    delete rm;
    return 0;
  }

  if (vis) {
    auto* ui = new G4UIExecutive(argc, argv);
    auto* vm = new G4VisExecutive("warnings");
    vm->Initialize();
    G4UImanager::GetUIpointer()->ApplyCommand("/control/execute vis.mac");
    ui->SessionStart();
    delete ui;
    delete vm;
    delete rm;
    return 0;
  }

  // straight lines from the detector centre, at the bin centres of pathlength.npz
  G4GeometryManager::GetInstance()->CloseGeometry(true);
  auto* nav = G4TransportationManager::GetTransportationManager()->GetNavigatorForTracking();
  std::ofstream out(rays);
  out << "theta_deg,phi_deg,rock_m,tunnel_m,void_m\n";
  int n = 0;
  auto run_ray = [&](double th, double ph) {
    const double t = th * deg, p = ph * deg;
    const G4ThreeVector u(std::sin(t) * std::sin(p), std::sin(t) * std::cos(p), std::cos(t));
    G4ThreeVector x(0, 0, 0);
    double rock = 0, tun = 0, vd = 0;
    G4VPhysicalVolume* vol = nav->LocateGlobalPointAndSetup(x, &u, false, false);
    for (int it = 0; vol && it < 100000; ++it) {
      double safety;
      const double s = nav->ComputeStep(x, u, 1e7 * m, safety);
      if (s == kInfinity || s > 1e6 * m) break;
      const G4String& nm = vol->GetName();
      if (nm == "Terrain") rock += s;
      else if (nm == "Tunnel") tun += s;
      else if (nm == "Void") vd += s;
      x += s * u;
      nav->SetGeometricallyLimitedStep();
      vol = nav->LocateGlobalPointAndSetup(x, &u, true);
    }
    return std::array<double, 3>{rock, tun, vd};
  };
  auto trace = [&](double th, double ph) {
    const auto v = run_ray(th, ph);
    out << th << "," << ph << "," << v[0] / m << "," << v[1] / m << ","
        << v[2] / m << "\n";
    ++n;
  };
  for (double th = 0.5; th < 80; th += 2.0) {
    for (double ph = 0.5; ph < 360; ph += 5.0) trace(th, ph);
  }
  for (const auto& r : extraRays) trace(r.first, r.second);

  // optional extra rays from a file (theta_deg,phi_deg per row)
  if (!raysIn.empty()) {
    std::ifstream in(raysIn);
    if (!in)
      G4Exception("g4check", "ray002", FatalException,
                  ("cannot open " + raysIn).c_str());
    std::string line;
    while (std::getline(in, line)) {
      std::istringstream is(line);
      double th, ph;
      char comma;
      if (!(is >> th >> comma >> ph)) continue;   // header / blank
      trace(th, ph);
    }
  }

  // ---- automatic through-void fan: measured chord vs analytic box chord ---
  if (geo->HasVoid() && voidFan) {
    const G4ThreeVector& c = geo->VoidCentre();
    const G4RotationMatrix& R = geo->VoidRotation();
    const G4ThreeVector hv = geo->VoidHalf();   // half sizes, E03: non-cubic
    const double h[3] = {hv.x(), hv.y(), hv.z()};
    // G4PVPlacement's G4RotationMatrix is the *frame* (world -> box) rotation,
    // so pRot maps world vectors into the box frame (verified against the
    // navigator by this very fan; the E02 cube could not tell, an E03 tilted
    // non-cubic box does).
    auto box_chord = [&](const G4ThreeVector& u) {
      const G4ThreeVector o = R * (-c);
      const G4ThreeVector d = R * u;
      const double od[3] = {o.x(), o.y(), o.z()};
      const double dd[3] = {d.x(), d.y(), d.z()};
      double t0 = -1e30, t1 = 1e30;
      for (int k = 0; k < 3; ++k) {
        if (std::abs(dd[k]) < 1e-12) {
          if (std::abs(od[k]) > h[k]) return 0.0;
        } else {
          double a = (-h[k] - od[k]) / dd[k], b = (h[k] - od[k]) / dd[k];
          if (a > b) std::swap(a, b);
          t0 = std::max(t0, a);
          t1 = std::min(t1, b);
        }
      }
      if (t1 <= t0 || t1 <= 0) return 0.0;
      return t1 - std::max(t0, 0.0);
    };
    // box frame -> world (inverse of the frame rotation) for the fan points
    const G4RotationMatrix Rw = R.inverse();
    // fan: for every box axis, a 3x3 grid of points in the box mid-plane
    // perpendicular to that axis, plus the 8 interior corners (half offsets),
    // seen from the detector.  This covers all six faces and both ends of an
    // elongated (non-cubic) box.  The points are *inside* the box: aiming at
    // the surface/edges makes the chord a grazing, ill-defined quantity.
    std::vector<G4ThreeVector> pts;
    const double off[3] = {-0.5, 0.0, 0.5};
    const G4ThreeVector e[3] = {G4ThreeVector(1, 0, 0), G4ThreeVector(0, 1, 0),
                                G4ThreeVector(0, 0, 1)};
    for (int k = 0; k < 3; ++k) {
      const int i = (k + 1) % 3, j = (k + 2) % 3;
      for (double a : off)
        for (double b : off)
          pts.push_back(c + Rw * (a * h[i] * e[i] + b * h[j] * e[j]));
    }
    for (int sx = -1; sx <= 1; sx += 2)
      for (int sy = -1; sy <= 1; sy += 2)
        for (int sz = -1; sz <= 1; sz += 2)
          pts.push_back(c + Rw * G4ThreeVector(0.5 * sx * h[0], 0.5 * sy * h[1],
                                               0.5 * sz * h[2]));
    std::vector<std::pair<double, double>> fan;
    for (const auto& p : pts) {
      const G4ThreeVector d = p.unit();
      double th = std::acos(std::max(-1.0, std::min(1.0, d.z()))) / deg;
      double ph = std::atan2(d.x(), d.y()) / deg;
      if (ph < 0) ph += 360.0;
      bool dup = false;
      for (const auto& q : fan)
        if (std::abs(q.first - th) < 1e-9 && std::abs(q.second - ph) < 1e-9)
          dup = true;
      if (!dup) fan.emplace_back(th, ph);
    }
    std::ofstream fout("rays_void_fan.csv");
    fout << "theta_deg,phi_deg,rock_m,tunnel_m,void_m,chord_expected_m,"
            "delta_m\n";
    double maxd = 0.0, vchord = -1.0;
    for (const auto& r : fan) {
      const auto v = run_ray(r.first, r.second);
      const double t = r.first * deg, p = r.second * deg;
      const G4ThreeVector u(std::sin(t) * std::sin(p),
                            std::sin(t) * std::cos(p), std::cos(t));
      const double expect = box_chord(u);
      const double d = v[2] - expect;
      maxd = std::max(maxd, std::abs(d));
      if (r.first < 1e-6) vchord = v[2];
      fout << r.first << "," << r.second << "," << v[0] / m << ","
           << v[1] / m << "," << v[2] / m << "," << expect / m << ","
           << d / m << "\n";
    }
    fout.close();
    G4cout << "void fan: " << fan.size() << " rays, max |void - analytic| = "
           << maxd / m << " m; vertical void chord = " << vchord / m << " m -> "
           << "rays_void_fan.csv" << G4endl;
    if (maxd > 1e-3 * m)
      G4Exception("g4check", "void003", FatalException,
                  "the navigator void chord disagrees with the analytic box");
  }

  // ---- detector bar corners vs detector_bars.csv and vs the navigator -----
  // (E06 notes §6.6: a tilted station must have its bars where the CSV says,
  // to 0.1 mm, before any tilted run.  The CSV corners carry the azimuth and
  // the tilt of the station; the placement rotation is the same matrix as in
  // sim/, so this pins the rotation sign and its composition on the tilted
  // box *and* the bar geometry.)
  if (!geo->Bars().empty()) {
    const std::string barsFile = cfg.Resolve(
        cfg.Has("det_bars_file") ? cfg.GetString("det_bars_file")
                                 : "detector_bars.csv");
    std::map<std::pair<int, int>, std::array<G4ThreeVector, 6>> csv;
    std::ifstream bin(barsFile);
    if (!bin)
      G4Exception("g4check", "bars001", FatalException,
                  ("cannot open " + barsFile).c_str());
    std::string line;
    while (std::getline(bin, line)) {
      if (line.empty() || line[0] == '#' || line.rfind("layer", 0) == 0) continue;
      std::vector<std::string> f;
      std::string cur;
      for (char cc : line) {
        if (cc == ',') { f.push_back(cur); cur.clear(); }
        else if (cc != ' ' && cc != '\r') cur.push_back(cc);
      }
      f.push_back(cur);
      if (f.size() < 26) continue;
      std::array<G4ThreeVector, 6> c;
      for (int i = 0; i < 6; ++i)
        c[i] = G4ThreeVector(std::stod(f[8 + 3 * i]), std::stod(f[9 + 3 * i]),
                             std::stod(f[10 + 3 * i])) * m;
      csv[{std::stoi(f[0]), std::stoi(f[3])}] = c;
    }
    double worstCsv = 0.0;
    int nIn = 0, nBadIn = 0, nBadOut = 0;
    std::ofstream dout("rays_det_fan.csv");
    dout << "layer,bar,corner,x,y,z,distance_to_csv_m,probe_in,probe_out\n";
    for (const auto& pb : geo->Bars()) {
      const auto it = csv.find({pb.layer, pb.bar});
      if (it == csv.end()) continue;
      G4ThreeVector c;
      for (const auto& q : pb.p) c += q;
      c /= 6.0;
      for (int i = 0; i < 6; ++i) {
        const G4ThreeVector& p = pb.p[i];
        double best = 1e30;
        for (const auto& q : it->second) best = std::min(best, (p - q).mag());
        worstCsv = std::max(worstCsv, best);
        const G4ThreeVector in = p + 1e-3 * m * (c - p).unit();
        const G4ThreeVector out = p + 1e-3 * m * (p - c).unit();
        G4VPhysicalVolume* vin = nav->LocateGlobalPointAndSetup(in, nullptr, false, false);
        G4VPhysicalVolume* vout = nav->LocateGlobalPointAndSetup(out, nullptr, false, false);
        const bool okIn = vin && vin->GetName() == "Bar" &&
                          vin->GetCopyNo() == 100 * pb.layer + pb.bar;
        const bool okOut = vout && vout->GetName() == "Bar" &&
                           vout->GetCopyNo() == 100 * pb.layer + pb.bar;
        nIn += okIn;
        nBadIn += !okIn;
        nBadOut += okOut;
        dout << pb.layer << "," << pb.bar << "," << i << "," << p.x() / m << ","
             << p.y() / m << "," << p.z() / m << "," << best / m << ","
             << (okIn ? 1 : 0) << "," << (okOut ? 1 : 0) << "\n";
      }
    }
    dout.close();
    G4cout << "detector corners vs detector_bars.csv: max deviation = "
           << worstCsv / m * 1e6 << " um (" << csv.size() << " bars)\n"
           << "detector corner fan: " << nIn << "/" << nIn + nBadIn
           << " inside probes locate their bar, " << nBadOut
           << " outside probes locate it (probe 1 mm) -> rays_det_fan.csv"
           << G4endl;
    if (worstCsv > 1e-5 * m)
      G4Exception("g4check", "bars002", FatalException,
                  "placed bars deviate from detector_bars.csv by more than 10 um");
    if (nBadIn || nBadOut)
      G4Exception("g4check", "bars003", FatalException,
                  "the navigator disagrees with the bar corners / the CSV");
  }

  G4cout << "traced " << n << " rays -> " << rays << G4endl;
  delete rm;
  return 0;
}
