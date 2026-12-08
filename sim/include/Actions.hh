#ifndef Actions_h
#define Actions_h 1
#include "G4UserEventAction.hh"
#include "G4UserRunAction.hh"
#include "G4UserStackingAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4RotationMatrix.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include <vector>

class Config;
class PrimaryGeneratorAction;

class RunAction : public G4UserRunAction {
public:
  explicit RunAction(const Config& cfg);
  void BeginOfRunAction(const G4Run*) override;
  void EndOfRunAction(const G4Run*) override;
private:
  const Config& fCfg;
};

// Per-bar accumulator for the full-geometry `bars` ntuple.
struct BarAcc {
  double edep = 0;   // MeV
  double len = 0;    // path length, cm
  double wx = 0, wy = 0, wz = 0;   // edep (or length) weighted position, m
  double w = 0;      // weight sum
};

class EventAction : public G4UserEventAction {
public:
  EventAction(const Config& cfg, const PrimaryGeneratorAction* gen);
  void BeginOfEventAction(const G4Event*) override;
  void EndOfEventAction(const G4Event*) override;
  // legacy telescope (filled by SteppingAction)
  void AddRock(double len, double opacity) { fRock += len; fOpacity += opacity; }
  void PlaneHit(int i, const G4ThreeVector& p, double ekin);
  // full geometry (filled by SteppingAction)
  bool Full() const { return fFull; }
  bool Entered() const { return fEntered; }
  void AddBefore(double len, double rho, bool tunnel) {
    if (tunnel) { fTunnelBefore += len; } else { fRockBefore += len; }
    fOpacityBefore += (len / m) * rho;   // m.w.e. = m x g/cm3
  }
  void EnvelopeEntry(const G4ThreeVector& pos, const G4ThreeVector& dir,
                     double ekin);
  void AddBarStep(int layer, int bar, double edep, double len,
                  const G4ThreeVector& p);
private:
  const PrimaryGeneratorAction* fGen;
  int fN;
  double fRock = 0, fOpacity = 0, fEkinFirst = -1;
  std::vector<bool> fHit;
  std::vector<G4ThreeVector> fPos;

  bool fFull = false;
  bool fEntered = false;
  double fRockBefore = 0, fTunnelBefore = 0, fOpacityBefore = 0;
  double fEkinEntry = 0;
  G4ThreeVector fEntryPos, fEntryDir;
  int fNl = 0, fNb = 0;
  std::vector<int> fLayerAsic;          // layer -> asic
  std::vector<BarAcc> fBars;            // layer * fNb + bar
  G4RotationMatrix fDetInv;             // world -> detector frame
};

class SteppingAction : public G4UserSteppingAction {
public:
  explicit SteppingAction(EventAction* ev) : fEv(ev) {}
  void UserSteppingAction(const G4Step*) override;
private:
  EventAction* fEv;
};

// Legacy mode: optionally kill all secondaries (only the primary muon is
// tracked). Full mode: keep secondaries created inside the detector envelope
// (region "Detector"), kill all others; the primary is always kept.
class StackingAction : public G4UserStackingAction {
public:
  StackingAction(bool kill, bool full) : fKillSec(kill), fFull(full) {}
  G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track*) override;
private:
  bool fKillSec;
  bool fFull;
};

class ActionInitialization : public G4VUserActionInitialization {
public:
  explicit ActionInitialization(const Config& cfg) : fCfg(cfg) {}
  void BuildForMaster() const override;
  void Build() const override;
private:
  const Config& fCfg;
};
#endif
