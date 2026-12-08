// Muography simulation of a lidar-mapped hill with an underground telescope.
//
// usage: megiddo_sim terrain.cfg [macro] [options]
//   options:  -t N          worker threads (default 1)
//             --sky         replace the rock by air (open-sky calibration)
//             --density X   override rock density [g/cm3]
//             --out FILE    override output file (.root or .csv)
//             --emin X      override min generated energy [GeV]
//                           (use ~0.2 for the open-sky reference run)
//             --theta-max X override the generator zenith range [deg]
//             --tunnel on|off  full mode: include the tunnel air volume
//             --disk-radius X  generation disk radius [m]
//             --gen-radius X   generation sphere radius [m] (default
//                              gen_radius; keep the start inside the world)
//             --gen-disk-center "x y z"  generation disk centre [m] (E02)
//             --outside-air air|vacuum  world material outside the rock
//             --void-shape none|box     optional air void in the rock
//             --void-size X             void cube edge [m]
//             --void-size-xyz "x y z"   void edges [m] (overrides --void-size)
//             --void-center "x y z"     void centre in the simulation frame [m]
//             --void-rot X              void rotation about the vertical [deg]
//             --void-rot-xyz "x y z"    full Euler rotation [deg] (see
//                                       DetectorConstruction.cc)
//             --void-material M         void material (default G4_AIR)
//             --window-theta "t1 t2"    generator zenith window [deg]
//             --window-phi "p1 p2"      generator azimuth window [deg, site
//                                       frame: from north towards east]
//             --det-tilt X            detector tilt about its X axis [deg]
//                                       (E07; default det_tilt_deg in the cfg)
//             --det-tilt-dir +1|-1     tilt towards +Y / -Y (default
//                                       det_tilt_dir in the cfg)
//   no macro: interactive session with vis.mac
#include "Actions.hh"
#include "Config.hh"
#include "DetectorConstruction.hh"

#include "FTFP_BERT.hh"
#include "G4RunManagerFactory.hh"
#include "G4UIExecutive.hh"
#include "G4UImanager.hh"
#include "G4VisExecutive.hh"

#include <cstdlib>
#include <string>

int main(int argc, char** argv) {
  if (argc < 2) {
    G4cerr << "usage: megiddo_sim terrain.cfg [macro] [-t N] [--sky] "
              "[--density X] [--out FILE] [--emin X] [--theta-max X] "
              "[--tunnel on|off] [--disk-radius X] [--gen-disk-center \"x y z\"] "
              "[--outside-air air|vacuum] "
              "[--void-shape none|box] [--void-size X] [--void-size-xyz \"x y z\"] "
              "[--void-center \"x y z\"] "
              "[--void-rot X] [--void-rot-xyz \"x y z\"] [--void-material M] "
              "[--window-theta \"t1 t2\"] [--window-phi \"p1 p2\"] "
              "[--det-tilt X] [--det-tilt-dir +1|-1]" << G4endl;
    return 1;
  }
  Config cfg(argv[1]);
  std::string macro;
  int threads = 1;
  for (int i = 2; i < argc; ++i) {
    std::string a = argv[i];
    if (a == "-t" && i + 1 < argc) threads = std::atoi(argv[++i]);
    else if (a == "--sky") cfg.Set("rock_material", "air");
    else if (a == "--density" && i + 1 < argc) cfg.Set("rock_density", argv[++i]);
    else if (a == "--out" && i + 1 < argc) cfg.Set("output", argv[++i]);
    else if (a == "--emin" && i + 1 < argc) cfg.Set("gen_emin_gev", argv[++i]);
    else if (a == "--theta-max" && i + 1 < argc)
      cfg.Set("gen_theta_max_deg", argv[++i]);
    else if (a == "--tunnel" && i + 1 < argc) cfg.Set("tunnel", argv[++i]);
    else if (a == "--disk-radius" && i + 1 < argc)
      cfg.Set("gen_disk_radius", argv[++i]);
    else if (a == "--gen-radius" && i + 1 < argc)
      cfg.Set("gen_radius", argv[++i]);
    else if (a == "--gen-disk-center" && i + 1 < argc)
      cfg.Set("gen_disk_center_m", argv[++i]);
    else if (a == "--outside-air" && i + 1 < argc)
      cfg.Set("outside_air_material", argv[++i]);
    else if (a == "--void-shape" && i + 1 < argc)
      cfg.Set("void_shape", argv[++i]);
    else if (a == "--void-size" && i + 1 < argc)
      cfg.Set("void_size_m", argv[++i]);
    else if (a == "--void-size-xyz" && i + 1 < argc)
      cfg.Set("void_size_xyz_m", argv[++i]);
    else if (a == "--void-center" && i + 1 < argc)
      cfg.Set("void_center_m", argv[++i]);
    else if (a == "--void-rot" && i + 1 < argc)
      cfg.Set("void_rot_deg", argv[++i]);
    else if (a == "--void-rot-xyz" && i + 1 < argc)
      cfg.Set("void_rot_xyz_deg", argv[++i]);
    else if (a == "--void-material" && i + 1 < argc)
      cfg.Set("void_material", argv[++i]);
    else if (a == "--window-theta" && i + 1 < argc) {
      std::istringstream ws(argv[++i]);
      double t1 = 0, t2 = 0;
      if (!(ws >> t1 >> t2))
        G4Exception("megiddo_sim", "cli001", FatalException,
                    "--window-theta needs two numbers 'theta_min theta_max' [deg]");
      cfg.Set("gen_window_theta_min_deg", std::to_string(t1));
      cfg.Set("gen_window_theta_max_deg", std::to_string(t2));
    } else if (a == "--det-tilt" && i + 1 < argc) {
      cfg.Set("det_tilt_deg", argv[++i]);
    } else if (a == "--det-tilt-dir" && i + 1 < argc) {
      cfg.Set("det_tilt_dir", argv[++i]);
    } else if (a == "--window-phi" && i + 1 < argc) {
      std::istringstream ws(argv[++i]);
      double p1 = 0, p2 = 0;
      if (!(ws >> p1 >> p2))
        G4Exception("megiddo_sim", "cli002", FatalException,
                    "--window-phi needs two numbers 'phi_min phi_max' [deg]");
      cfg.Set("gen_window_phi_min_deg", std::to_string(p1));
      cfg.Set("gen_window_phi_max_deg", std::to_string(p2));
    }
    else macro = a;
  }

  G4UIExecutive* ui = macro.empty() ? new G4UIExecutive(argc, argv) : nullptr;

  auto* rm = G4RunManagerFactory::CreateRunManager(
      threads > 1 ? G4RunManagerType::Default : G4RunManagerType::Serial);
  if (threads > 1) rm->SetNumberOfThreads(threads);
  rm->SetUserInitialization(new DetectorConstruction(cfg));
  rm->SetUserInitialization(new FTFP_BERT(0));
  rm->SetUserInitialization(new ActionInitialization(cfg));

  auto* uim = G4UImanager::GetUIpointer();
  G4VisManager* vis = nullptr;
  if (ui) {
    vis = new G4VisExecutive("warnings");
    vis->Initialize();
    uim->ApplyCommand("/control/execute vis.mac");
    ui->SessionStart();
    delete ui;
  } else {
    uim->ApplyCommand("/control/execute " + macro);
  }
  delete vis;
  delete rm;
  return 0;
}
