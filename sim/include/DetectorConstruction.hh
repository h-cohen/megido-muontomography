#ifndef DetectorConstruction_h
#define DetectorConstruction_h 1
#include "G4VUserDetectorConstruction.hh"
#include "G4ThreeVector.hh"

class Config;
class G4Material;
class G4LogicalVolume;

// geometric_mode = legacy (default):
//   World (air) > Terrain (rock, tessellated from the lidar mesh)
//     > Cavity (air cube around the telescope) > Plane_0..n-1 (scintillator)
// geometry_mode = full:
//   World (air) > Terrain (rock) [> Tunnel (air, tunnel.tmesh)]
//     > Detector (air envelope box, rotated to det_azimuth_y_deg)
//       > 4 x 23 triangular scintillator bars (detector_bars.csv)
class DetectorConstruction : public G4VUserDetectorConstruction {
public:
  explicit DetectorConstruction(const Config& cfg) : fCfg(cfg) {}
  G4VPhysicalVolume* Construct() override;
private:
  G4Material* BuildRock() const;
  void BuildLegacy(G4LogicalVolume* worldL, G4Material* rock, G4Material* scint);
  void BuildFull(G4LogicalVolume* worldL, G4Material* rock, G4Material* scint);
  const Config& fCfg;
};
#endif
