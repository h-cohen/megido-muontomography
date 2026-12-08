#ifndef MuonFlux_h
#define MuonFlux_h 1
// Sea-level muon intensity, Guan et al. (2015), arXiv:1509.06176:
// modified Gaisser formula valid also at low energy and large zenith.
// Samples (E, theta) with weight I(E,theta) sin(theta), i.e. muons crossing
// a disk held perpendicular to their direction.
//
// Angular window (E03).  The tabulated CDF can be restricted to
//   theta in [theta_min, theta_max]  and  phi in [phi_min, phi_max]
// in the *site* frame (X east, Y north, Z up; phi measured from north
// towards east, i.e. the same convention as PrimaryGeneratorAction's sky
// vector and the ntuple's theta0_deg/phi0_deg).  Intensity() is azimuth
// independent, so the window enters the normalisation as the exact solid
// angle factor dPhi: with dOmega = dPhi (cos t_i - cos t_{i+1}) the
// restricted quadrature gives the flux through a perpendicular disk
// integrated over the window [cm^-2 s^-1].  Hence the exposure
//   T = N / (Integral() * A_disk)
// is the windowed exposure with Phi_window integrated exactly (same
// quadrature as before, no acceptance rejection).
//
// The default window (theta >= 0, full phi) reproduces the pre-E03
// generator bit for bit: the theta grid, the CDF values, the number of
// random draws and their order all stay identical.
#include <vector>

class Config;

struct FluxWindow {
  double theta_min_deg = 0.;
  double theta_max_deg = 90.;
  double phi_min_deg = 0.;
  double phi_max_deg = 360.;
  bool IsDefault() const {
    return theta_min_deg == 0. && phi_min_deg == 0. &&
           phi_max_deg == 360.;
  }
  double DphiDeg() const { return phi_max_deg - phi_min_deg; }
};

// Window from the config keys
//   gen_window_theta_min_deg (default 0)
//   gen_window_theta_max_deg (default gen_theta_max_deg)
//   gen_window_phi_min_deg, gen_window_phi_max_deg (default 0, 360)
// Validated: 0 <= theta_min < theta_max <= 90 deg, 0 <= span(phi) <= 360.
FluxWindow WindowFromConfig(const Config& cfg);

class MuonFlux {
public:
  MuonFlux(double thetaMaxDeg, double eMinGeV, double eMaxGeV,
           int nTheta = 360, int nE = 400);
  MuonFlux(const FluxWindow& window, double eMinGeV, double eMaxGeV,
           int nTheta = 360, int nE = 400);
  // intensity [cm^-2 s^-1 sr^-1 GeV^-1]
  static double Intensity(double eGeV, double cosTheta);
  // flux through a perpendicular disk, integrated over the generated
  // (E, theta, phi) range/window [cm^-2 s^-1]
  double Integral() const { return fTotal; }
  const FluxWindow& Window() const { return fWindow; }
  // draws theta [rad], phi [rad, site frame] and total energy E [GeV]
  void Sample(double& theta, double& phi, double& eGeV) const;
private:
  void Build(double eMinGeV, double eMaxGeV, int nT, int nE);
  std::vector<double> fCdf, fTheta, fLogE;
  FluxWindow fWindow;
  double fPhiMin = 0., fDPhi = 0.;
  double fTotal = 0;
};
#endif
