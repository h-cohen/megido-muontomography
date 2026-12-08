#ifndef PrimaryGeneratorAction_h
#define PrimaryGeneratorAction_h 1
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4ThreeVector.hh"
#include "MuonFlux.hh"

class Config;
class G4ParticleGun;

// Cosmic muons aimed at the telescope: direction from the flux, start point
// on a sphere of radius gen_radius around the telescope (above the terrain),
// laterally offset uniformly within a disk of radius gen_disk_radius
// perpendicular to the direction. One event = A_disk * flux_integral^-1 s.
//
// gen_disk_center_m "x y z" [m] moves the centre of that disk (and of the
// sphere it is taken on) to the given point, with the disk still
// perpendicular to the sampled direction; the default 0 0 0 keeps the E00/E01
// behaviour bit-identical. Used by the E02 Amendment A targeted generator,
// where the disk is centred on the void and the radius covers its
// multiple-scattering margin.
//
// E03 angular window: gen_window_theta_min_deg/gen_window_theta_max_deg and
// gen_window_phi_min_deg/gen_window_phi_max_deg restrict the sampled flux to
// that (theta, phi) rectangle of the site frame (see MuonFlux.hh).  The
// exposure written by the run action is then N / (Phi_window * A_disk).
class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction {
public:
  explicit PrimaryGeneratorAction(const Config& cfg);
  ~PrimaryGeneratorAction() override;
  void GeneratePrimaries(G4Event*) override;
  // last generated values, read by EventAction
  double Energy() const { return fE; }        // total energy [GeV]
  double Theta() const { return fTheta; }     // zenith [rad]
  double Phi() const { return fPhi; }         // azimuth from north, clockwise [rad]
  int Pdg() const { return fPdg; }
  double DiskRadius() const { return fGenR; }  // offset in the disk [m]
  const G4ThreeVector& DiskCenter() const { return fC; }
  const FluxWindow& Window() const { return fWindow; }
  double WindowFlux() const { return fFlux.Integral(); }   // [cm^-2 s^-1]
private:
  G4ParticleGun* fGun;
  FluxWindow fWindow;                         // angular window (E03)
  MuonFlux fFlux;
  double fRgen, fRdisk, fMuPlus;
  G4ThreeVector fC;                           // disk centre, sim frame [mm]
  double fE = 0, fTheta = 0, fPhi = 0, fGenR = 0;
  int fPdg = 0;
};
#endif
