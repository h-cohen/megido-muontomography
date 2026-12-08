#include "Actions.hh"
#include "Config.hh"
#include "DetectorFrame.hh"
#include "MuonFlux.hh"
#include "PrimaryGeneratorAction.hh"

#include "G4AnalysisManager.hh"
#include "G4Event.hh"
#include "G4Exception.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4Region.hh"
#include "G4Run.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>

// ---------------------------------------------------------------- run
RunAction::RunAction(const Config& cfg) : fCfg(cfg) {
  auto* am = G4AnalysisManager::Instance();
  am->SetVerboseLevel(1);
  const std::string out = fCfg.GetString("output");
  if (out.size() > 5 && out.substr(out.size() - 5) == ".root")
    am->SetNtupleMerging(true);
  const std::string mode =
      fCfg.Has("geometry_mode") ? fCfg.GetString("geometry_mode") : "legacy";
  if (mode == "full") {
    // one row per event that deposits energy in >= 1 bar
    am->CreateNtuple("events", "muons entering the detector envelope");
    for (const char* c : {"event", "pdg", "E0_GeV", "theta0_deg", "phi0_deg",
                          "theta_true_deg", "phi_true_deg", "lx_entry_m",
                          "ly_entry_m", "lz_entry_m", "Ekin_entry_GeV",
                          "rock_before_m", "tunnel_before_m",
                          "opacity_before_mwe", "gen_disk_r_m"})
      am->CreateNtupleDColumn(c);
    am->FinishNtuple();
    // one row per bar crossed by the primary muon
    am->CreateNtuple("bars", "bar energy deposits");
    for (const char* c : {"event", "layer", "asic", "bar", "edep_MeV",
                          "pathlen_cm", "lx_m", "ly_m", "lz_m"})
      am->CreateNtupleDColumn(c);
    am->FinishNtuple();
  } else {
    am->CreateNtuple("hits", "muons crossing all telescope planes");
    for (const char* c : {"event", "pdg", "E0_GeV", "theta0_deg", "phi0_deg",
                          "rock_m", "opacity_mwe", "Ekin_plane0_GeV"})
      am->CreateNtupleDColumn(c);
    const int n = static_cast<int>(fCfg.Get("n_planes"));
    for (int i = 0; i < n; ++i)
      for (const char* a : {"x", "y", "z"})
        am->CreateNtupleDColumn(std::string(a) + std::to_string(i) + "_m");
    am->FinishNtuple();
  }
}

void RunAction::BeginOfRunAction(const G4Run*) {
  G4AnalysisManager::Instance()->OpenFile(fCfg.GetString("output"));
}

void RunAction::EndOfRunAction(const G4Run* run) {
  auto* am = G4AnalysisManager::Instance();
  am->Write();
  am->CloseFile();
  if (!isMaster) return;
  const long n = run->GetNumberOfEvent();
  if (n == 0) return;
  const FluxWindow win = WindowFromConfig(fCfg);
  MuonFlux flux(win, fCfg.Get("gen_emin_gev"), fCfg.Get("gen_emax_gev"), 360,
                400);
  const double rd = fCfg.Get("gen_disk_radius") * 100.;      // cm
  const double area = M_PI * rd * rd;                        // cm2
  const double rate = flux.Integral() * area;                // muons / s
  const double t = n / rate;
  std::ostringstream s;
  s << "events generated          " << n << "\n"
    << "flux integral (gen range) " << flux.Integral() << " cm^-2 s^-1\n"
    << "generation disk area      " << area << " cm2\n"
    << "generation theta max      " << win.theta_max_deg << " deg\n"
    << "generation disk centre    "
    << (fCfg.Has("gen_disk_center_m") ? fCfg.GetString("gen_disk_center_m")
                                      : std::string("0 0 0"))
    << " m\n"
    << "equivalent exposure       " << t << " s = " << t / 86400. << " days\n"
    << "  (rate of hits per second = rows in ntuple / exposure)\n"
    << "generator window theta    [" << win.theta_min_deg << ", "
    << win.theta_max_deg << "] deg\n"
    << "generator window phi      [" << win.phi_min_deg << ", "
    << win.phi_max_deg << "] deg (site frame, from north towards east)\n"
    << "flux integral (window)    " << flux.Integral() << " cm^-2 s^-1\n"
    << "exposure basis            N / (Phi_window * A_disk), A_disk = pi r^2\n";
  G4cout << "\n==== Muography run summary ====\n" << s.str() << G4endl;
  std::ofstream f(fCfg.GetString("output") + ".summary.txt");
  f << s.str();
  // ntuple metadata sidecar (G4 11.4.3 has no analysis annotation API):
  // the generator window and the windowed flux, keyed to the ntuple file.
  std::ofstream m(fCfg.GetString("output") + ".meta.json");
  m << std::setprecision(12);
  m << "{\n  \"generator\": \"guan2015-modified-gaisser\",\n"
    << "  \"window\": {\"theta_min_deg\": " << win.theta_min_deg
    << ", \"theta_max_deg\": " << win.theta_max_deg
    << ", \"phi_min_deg\": " << win.phi_min_deg
    << ", \"phi_max_deg\": " << win.phi_max_deg
    << ", \"is_default\": " << (win.IsDefault() ? "true" : "false") << "},\n"
    << "  \"phi_window_cm2_s\": " << flux.Integral() << ",\n"
    << "  \"energy_range_gev\": [" << fCfg.Get("gen_emin_gev") << ", "
    << fCfg.Get("gen_emax_gev") << "],\n"
    << "  \"disk_radius_m\": " << fCfg.Get("gen_disk_radius") << ",\n"
    << "  \"disk_area_cm2\": " << area << ",\n"
    << "  \"events\": " << n << ",\n"
    << "  \"exposure_s\": " << t << "\n}\n";
}

// ---------------------------------------------------------------- event
EventAction::EventAction(const Config& cfg, const PrimaryGeneratorAction* gen)
    : fGen(gen), fN(static_cast<int>(cfg.Get("n_planes"))) {
  fFull = cfg.Has("geometry_mode") && cfg.GetString("geometry_mode") == "full";
  if (fFull) {
    fNl = static_cast<int>(cfg.Get("det_n_layers"));
    fNb = static_cast<int>(cfg.Get("det_n_bars"));
    fBars.assign(static_cast<size_t>(fNl) * fNb, BarAcc());
    fLayerAsic.assign(fNl, -1);
    std::istringstream iss(cfg.GetString("det_asic_to_layer"));
    for (int a = 0; a < fNl; ++a) {
      int layer = -1;
      if (!(iss >> layer))
        G4Exception("EventAction", "act001", FatalException,
                    "det_asic_to_layer needs one layer per asic");
      if (layer < 0 || layer >= fNl)
        G4Exception("EventAction", "act002", FatalException,
                    "det_asic_to_layer holds an invalid layer");
      fLayerAsic[layer] = a;
    }
    for (int l = 0; l < fNl; ++l)
      if (fLayerAsic[l] < 0)
        G4Exception("EventAction", "act003", FatalException,
                    "det_asic_to_layer does not cover every layer");
    // world -> detector frame: the inverse of the full placement rotation
    // (+Y to det_azimuth_y_deg, then det_tilt_deg about the detector X axis;
    // E07 Phase A).  At zero tilt this is the historical Rz(+azimuth).
    fDetInv = DetectorRotation(cfg).inverse();
  }
}

void EventAction::BeginOfEventAction(const G4Event*) {
  fRock = fOpacity = 0;
  fEkinFirst = -1;
  fHit.assign(fN, false);
  fPos.assign(fN, G4ThreeVector());
  if (!fFull) return;
  fEntered = false;
  fRockBefore = fTunnelBefore = fOpacityBefore = 0;
  fEkinEntry = 0;
  fEntryPos = fEntryDir = G4ThreeVector();
  for (auto& b : fBars) b = BarAcc();
}

void EventAction::PlaneHit(int i, const G4ThreeVector& p, double ekin) {
  if (i < 0 || i >= fN || fHit[i]) return;
  fHit[i] = true;
  fPos[i] = p;
  if (i == 0) fEkinFirst = ekin;
}

void EventAction::EnvelopeEntry(const G4ThreeVector& pos,
                                const G4ThreeVector& dir, double ekin) {
  if (fEntered) return;
  fEntered = true;
  fEntryPos = fDetInv * pos;      // detector-frame entry point
  fEntryDir = dir;
  fEkinEntry = ekin;
}

void EventAction::AddBarStep(int layer, int bar, double edep, double len,
                             const G4ThreeVector& p) {
  if (layer < 0 || layer >= fNl || bar < 0 || bar >= fNb) return;
  BarAcc& a = fBars[static_cast<size_t>(layer) * fNb + bar];
  a.edep += edep;
  a.len += len;
  const double w = edep > 0 ? edep : len;
  a.wx += w * p.x();
  a.wy += w * p.y();
  a.wz += w * p.z();
  a.w += w;
}

void EventAction::EndOfEventAction(const G4Event* evt) {
  auto* am = G4AnalysisManager::Instance();

  if (fFull) {
    bool any = false;
    for (const auto& b : fBars)
      if (b.edep > 0) { any = true; break; }
    if (!any) return;
    // arrival direction (the muon travels upwards: the sky direction is -u)
    const G4ThreeVector arr = -fEntryDir;
    const double th = std::acos(std::clamp(arr.z(), -1., 1.)) / deg;
    const double ph = std::atan2(arr.x(), arr.y()) / deg;
    int c = 0;
    am->FillNtupleDColumn(0, c++, evt->GetEventID());
    am->FillNtupleDColumn(0, c++, fGen->Pdg());
    am->FillNtupleDColumn(0, c++, fGen->Energy());
    am->FillNtupleDColumn(0, c++, fGen->Theta() / deg);
    am->FillNtupleDColumn(0, c++, fGen->Phi() / deg);
    am->FillNtupleDColumn(0, c++, th);
    am->FillNtupleDColumn(0, c++, ph < 0 ? ph + 360. : ph);
    am->FillNtupleDColumn(0, c++, fEntryPos.x() / m);
    am->FillNtupleDColumn(0, c++, fEntryPos.y() / m);
    am->FillNtupleDColumn(0, c++, fEntryPos.z() / m);
    am->FillNtupleDColumn(0, c++, fEkinEntry / GeV);
    am->FillNtupleDColumn(0, c++, fRockBefore / m);
    am->FillNtupleDColumn(0, c++, fTunnelBefore / m);
    am->FillNtupleDColumn(0, c++, fOpacityBefore);
    am->FillNtupleDColumn(0, c++, fGen->DiskRadius());
    am->AddNtupleRow(0);

    for (int l = 0; l < fNl; ++l) {
      for (int b = 0; b < fNb; ++b) {
        const BarAcc& a = fBars[static_cast<size_t>(l) * fNb + b];
        if (a.w <= 0) continue;
        const G4ThreeVector loc = fDetInv * (G4ThreeVector(a.wx, a.wy, a.wz) / a.w);
        c = 0;
        am->FillNtupleDColumn(1, c++, evt->GetEventID());
        am->FillNtupleDColumn(1, c++, l);
        am->FillNtupleDColumn(1, c++, fLayerAsic[l]);
        am->FillNtupleDColumn(1, c++, b);
        am->FillNtupleDColumn(1, c++, a.edep / MeV);
        am->FillNtupleDColumn(1, c++, a.len / cm);
        am->FillNtupleDColumn(1, c++, loc.x() / m);
        am->FillNtupleDColumn(1, c++, loc.y() / m);
        am->FillNtupleDColumn(1, c++, loc.z() / m);
        am->AddNtupleRow(1);
      }
    }
    return;
  }

  for (bool h : fHit)
    if (!h) return;                       // require all planes
  int c = 0;
  am->FillNtupleDColumn(c++, evt->GetEventID());
  am->FillNtupleDColumn(c++, fGen->Pdg());
  am->FillNtupleDColumn(c++, fGen->Energy());
  am->FillNtupleDColumn(c++, fGen->Theta() / deg);
  am->FillNtupleDColumn(c++, fGen->Phi() / deg);
  am->FillNtupleDColumn(c++, fRock / m);
  am->FillNtupleDColumn(c++, fOpacity);
  am->FillNtupleDColumn(c++, fEkinFirst / GeV);
  for (int i = 0; i < fN; ++i) {
    am->FillNtupleDColumn(c++, fPos[i].x() / m);
    am->FillNtupleDColumn(c++, fPos[i].y() / m);
    am->FillNtupleDColumn(c++, fPos[i].z() / m);
  }
  am->AddNtupleRow();
}

// ---------------------------------------------------------------- step
void SteppingAction::UserSteppingAction(const G4Step* step) {
  const G4Track* trk = step->GetTrack();
  const bool primary = trk->GetParentID() == 0;
  const G4StepPoint* pre = step->GetPreStepPoint();
  const G4VPhysicalVolume* vol = pre->GetPhysicalVolume();
  if (!vol) return;
  const G4String& name = vol->GetName();

  if (fEv->Full()) {
    // energy deposited in a bar: primary and (kept) secondaries inside the
    // detector envelope; only the primary contributes path length/position
    if (name == "Bar") {
      const int cn = vol->GetCopyNo();
      const G4ThreeVector mid = 0.5 * (pre->GetPosition() +
                                       step->GetPostStepPoint()->GetPosition());
      fEv->AddBarStep(cn / 100, cn % 100, step->GetTotalEnergyDeposit(),
                      primary ? step->GetStepLength() : 0.0, mid);
    }
    if (!primary) return;
    if (!fEv->Entered()) {
      const double len = step->GetStepLength();
      const double rho = pre->GetMaterial()->GetDensity() / (g / cm3);
      if (name == "Terrain") fEv->AddBefore(len, rho, false);
      else if (name == "Tunnel") fEv->AddBefore(len, rho, true);
      const G4StepPoint* post = step->GetPostStepPoint();
      const G4VPhysicalVolume* qv = post->GetPhysicalVolume();
      if (qv && qv->GetName() == "Detector" &&
          post->GetStepStatus() == fGeomBoundary)
        fEv->EnvelopeEntry(post->GetPosition(), post->GetMomentumDirection(),
                           post->GetKineticEnergy());
    }
    return;
  }

  if (!primary) return;                   // legacy: primary muon only

  if (name == "Terrain") {
    const double len = step->GetStepLength();
    const double rho = pre->GetMaterial()->GetDensity() / (g / cm3);
    fEv->AddRock(len, (len / m) * rho);   // m.w.e. = m x g/cm3
  } else if (name == "Plane" && pre->GetStepStatus() == fGeomBoundary) {
    fEv->PlaneHit(vol->GetCopyNo(), pre->GetPosition(), pre->GetKineticEnergy());
  }
}

// ---------------------------------------------------------------- stack
G4ClassificationOfNewTrack StackingAction::ClassifyNewTrack(const G4Track* t) {
  if (t->GetParentID() == 0) return fUrgent;
  if (!fFull) return fKillSec ? fKill : fUrgent;
  // full mode: keep secondaries created inside the detector envelope
  const G4VPhysicalVolume* vol = t->GetVolume();
  const G4LogicalVolume* lv = vol ? vol->GetLogicalVolume() : nullptr;
  const G4Region* reg = lv ? lv->GetRegion() : nullptr;
  if (reg && reg->GetName() == "Detector") return fUrgent;
  return fKill;
}

// ---------------------------------------------------------------- init
void ActionInitialization::BuildForMaster() const {
  SetUserAction(new RunAction(fCfg));
}

void ActionInitialization::Build() const {
  auto* gen = new PrimaryGeneratorAction(fCfg);
  SetUserAction(gen);
  SetUserAction(new RunAction(fCfg));
  auto* ev = new EventAction(fCfg, gen);
  SetUserAction(ev);
  SetUserAction(new SteppingAction(ev));
  const bool full = fCfg.Has("geometry_mode") &&
                    fCfg.GetString("geometry_mode") == "full";
  SetUserAction(
      new StackingAction(fCfg.Get("kill_secondaries", 1) != 0, full));
}
