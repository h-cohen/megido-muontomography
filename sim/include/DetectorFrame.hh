#ifndef DetectorFrame_h
#define DetectorFrame_h 1
// Detector-frame convention, shared by the simulation (DetectorConstruction,
// Actions) and by g4check, so that the placement, the world -> detector
// inverse and the analysis can never drift apart.
//
// cfg keys: det_azimuth_y_deg (bearing of the detector +Y axis, clockwise
// from north), det_tilt_deg (E07 Phase A, default 0) and det_tilt_dir (+1/-1,
// default +1).
//
// The returned matrix is the *world <- detector* rotation (its columns are
// the detector X, Y and Z axes in the simulation frame), i.e. exactly
// `build_geometry.det_rotation` and `void_detection.detector_rotation`.
// With a tilt the normal (+Z) leans towards the detector +Y axis for
// det_tilt_dir = +1 (towards -Y for -1).
//
// Geant4: G4PVPlacement with a G4Transform3D applies the matrix to the
// object's local coordinates (x_mother = R x_local), so this matrix is passed
// as is; the world -> detector map used by the ntuple (`fDetInv`, the bar
// corners of detector_bars.csv) is its inverse.

#include "Config.hh"

#include "G4Exception.hh"
#include "G4RotationMatrix.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"

#include <cmath>

inline G4RotationMatrix DetectorRotation(const Config& cfg) {
  const double az = cfg.Get("det_azimuth_y_deg");
  const double tilt = cfg.Get("det_tilt_deg", 0.0);
  const double dir = cfg.Get("det_tilt_dir", 1.0) >= 0.0 ? 1.0 : -1.0;
  if (!(tilt >= 0.0 && tilt < 90.0))
    G4Exception("DetectorRotation", "det001", FatalException,
                "det_tilt_deg must be in [0, 90)");
  G4RotationMatrix m;
  m.rotateZ(-az * deg);            // pre-E07 path, bit for bit
  if (tilt == 0.0) return m;
  // detector axes in the world (build_geometry.det_rotation with the tilt):
  //   X = (cos a, -sin a, 0)
  //   Y = (sin a cos t, cos a cos t, -sin t)
  //   Z = (sin a sin t, cos a sin t, cos t),  t = tilt_dir * tilt
  const double a = az * deg, t = dir * tilt * deg;
  const double ca = std::cos(a), sa = std::sin(a);
  const double ct = std::cos(t), st = std::sin(t);
  return G4RotationMatrix(G4ThreeVector(ca, -sa, 0.0),
                          G4ThreeVector(sa * ct, ca * ct, -st),
                          G4ThreeVector(sa * st, ca * st, ct));
}

#endif
