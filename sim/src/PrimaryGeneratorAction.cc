#include "PrimaryGeneratorAction.hh"
#include "Config.hh"
#include "MuonFlux.hh"

#include "G4Event.hh"
#include "G4Exception.hh"
#include "G4MuonMinus.hh"
#include "G4MuonPlus.hh"
#include "G4ParticleGun.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"
#include <cmath>
#include <sstream>

PrimaryGeneratorAction::PrimaryGeneratorAction(const Config& cfg)
    : fGun(new G4ParticleGun(1)),
      fWindow(WindowFromConfig(cfg)),
      fFlux(fWindow, cfg.Get("gen_emin_gev"), cfg.Get("gen_emax_gev")),
      fRgen(cfg.Get("gen_radius") * m),
      fRdisk(cfg.Get("gen_disk_radius") * m),
      fMuPlus(cfg.Get("gen_mu_plus_fraction", 0.555)) {
  // optional angular window (E03): the flux (and hence the exposure) is
  // restricted to theta in [theta_min, theta_max], phi in [phi_min, phi_max]
  // of the site frame.  Without the gen_window_* keys the window is the
  // full sky and this class is the pre-E03 generator bit for bit.
  // optional disk centre (E02 Amendment A targeted generator); the default
  // 0 0 0 reproduces the E00/E01 start point exactly.
  if (cfg.Has("gen_disk_center_m")) {
    std::istringstream cs(cfg.GetString("gen_disk_center_m"));
    double cx = 0, cy = 0, cz = 0;
    if (!(cs >> cx >> cy >> cz))
      G4Exception("PrimaryGeneratorAction", "gen001", FatalException,
                  "gen_disk_center_m must be three numbers 'x y z' [m]");
    fC = G4ThreeVector(cx * m, cy * m, cz * m);
  }
}

PrimaryGeneratorAction::~PrimaryGeneratorAction() { delete fGun; }

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* evt) {
  double theta, phi, eGeV;
  fFlux.Sample(theta, phi, eGeV);
  // unit vector towards the sky (where the muon comes from); phi is the
  // site-frame azimuth from north towards east, already inside the window
  const G4ThreeVector sky(std::sin(theta) * std::sin(phi),
                          std::sin(theta) * std::cos(phi), std::cos(theta));
  const G4ThreeVector u = -sky;                       // momentum direction
  const G4ThreeVector e1 = sky.orthogonal().unit();
  const G4ThreeVector e2 = sky.cross(e1).unit();
  const double r = fRdisk * std::sqrt(G4UniformRand());
  const double a = 2. * M_PI * G4UniformRand();
  // start point: on the generation sphere of radius gen_radius about the
  // disk centre, offset r in the plane perpendicular to the direction.  With
  // the centre at the origin this is the original E00/E01 expression; with a
  // centre it is the same construction moved there (the line through the
  // offset point is extended back along the direction to the sphere).
  const G4ThreeVector start =
      fC + sky * fRgen + r * (std::cos(a) * e1 + std::sin(a) * e2);

  const bool plus = G4UniformRand() < fMuPlus;
  auto* def = plus ? static_cast<G4ParticleDefinition*>(G4MuonPlus::Definition())
                   : static_cast<G4ParticleDefinition*>(G4MuonMinus::Definition());
  const double mass = def->GetPDGMass();
  const double eTot = std::max(eGeV * GeV, mass * 1.0001);
  fGun->SetParticleDefinition(def);
  fGun->SetParticleEnergy(eTot - mass);               // kinetic
  fGun->SetParticleMomentumDirection(u);
  fGun->SetParticlePosition(start);
  fGun->GeneratePrimaryVertex(evt);

  fE = eTot / GeV;
  fTheta = theta;
  fPhi = phi;
  fPdg = def->GetPDGEncoding();
  fGenR = r / m;                                      // disk-frame radius [m]
}
