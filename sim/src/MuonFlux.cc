#include "MuonFlux.hh"
#include "Config.hh"
#include "G4Exception.hh"
#include "Randomize.hh"
#include <algorithm>
#include <cmath>

double MuonFlux::Intensity(double E, double c) {
  // effective cos(theta) accounting for Earth curvature
  const double P1 = 0.102573, P2 = -0.068287, P3 = 0.958633,
               P4 = 0.0407253, P5 = 0.817285;
  c = std::max(c, 1e-6);
  const double cs = std::sqrt((c * c + P1 * P1 + P2 * std::pow(c, P3) +
                               P4 * std::pow(c, P5)) /
                              (1. + P1 * P1 + P2 + P4));
  const double a = E * (1. + 3.64 / (E * std::pow(cs, 1.29)));
  return 0.14 * std::pow(a, -2.7) *
         (1. / (1. + 1.1 * E * cs / 115.) + 0.054 / (1. + 1.1 * E * cs / 850.));
}

FluxWindow WindowFromConfig(const Config& cfg) {
  FluxWindow w;
  w.theta_min_deg = cfg.Get("gen_window_theta_min_deg", 0.);
  w.theta_max_deg = cfg.Get("gen_window_theta_max_deg",
                            cfg.Get("gen_theta_max_deg"));
  w.phi_min_deg = cfg.Get("gen_window_phi_min_deg", 0.);
  w.phi_max_deg = cfg.Get("gen_window_phi_max_deg", 360.);
  if (!(w.theta_min_deg >= 0. && w.theta_max_deg > w.theta_min_deg &&
        w.theta_max_deg <= 90.))
    G4Exception("MuonFlux", "win001", FatalException,
                "generator window needs 0 <= theta_min < theta_max <= 90 deg");
  if (!(w.phi_min_deg >= 0. && w.DphiDeg() > 0. && w.DphiDeg() <= 360.))
    G4Exception("MuonFlux", "win002", FatalException,
                "generator window needs phi_max > phi_min and a span <= 360 deg");
  return w;
}

MuonFlux::MuonFlux(double thetaMaxDeg, double eMinGeV, double eMaxGeV, int nT,
                   int nE) {
  fWindow.theta_max_deg = thetaMaxDeg;
  Build(eMinGeV, eMaxGeV, nT, nE);
}

MuonFlux::MuonFlux(const FluxWindow& window, double eMinGeV, double eMaxGeV,
                   int nT, int nE)
    : fWindow(window) {
  Build(eMinGeV, eMaxGeV, nT, nE);
}

void MuonFlux::Build(double eMin, double eMax, int nT, int nE) {
  if (!(fWindow.theta_min_deg >= 0. && fWindow.theta_max_deg > fWindow.theta_min_deg &&
        fWindow.theta_max_deg <= 90.) ||
      !(fWindow.phi_min_deg >= 0. && fWindow.DphiDeg() > 0. &&
        fWindow.DphiDeg() <= 360.))
    G4Exception("MuonFlux", "win003", FatalException,
                "invalid generator window (see MuonFlux.hh)");
  // phi window in radians [rad]; the default (360 deg) is 2*pi exactly so
  // that the CDF and the sampled phi stay bit-identical to the pre-E03 code.
  if (fWindow.IsDefault()) {
    fPhiMin = 0.;
    fDPhi = 2. * M_PI;
  } else {
    fPhiMin = fWindow.phi_min_deg * M_PI / 180.;
    fDPhi = fWindow.DphiDeg() * M_PI / 180.;
  }
  const double tmin = fWindow.theta_min_deg * M_PI / 180.;
  const double tmax = fWindow.theta_max_deg * M_PI / 180.;
  const double l0 = std::log(eMin), l1 = std::log(eMax);
  fTheta.resize(nT + 1);
  fLogE.resize(nE + 1);
  for (int i = 0; i <= nT; ++i) fTheta[i] = tmin + (tmax - tmin) * i / nT;
  for (int j = 0; j <= nE; ++j) fLogE[j] = l0 + (l1 - l0) * j / nE;
  fCdf.assign(static_cast<size_t>(nT) * nE, 0.);
  double sum = 0;
  for (int i = 0; i < nT; ++i) {
    const double t = 0.5 * (fTheta[i] + fTheta[i + 1]);
    // solid angle of the theta cell restricted to the phi window; with the
    // default window fDPhi == 2*pi bit-exactly, so this equals the old code
    const double dCos = std::cos(fTheta[i]) - std::cos(fTheta[i + 1]);
    const double dOmega = fDPhi * dCos;
    for (int j = 0; j < nE; ++j) {
      const double e0 = std::exp(fLogE[j]), e1 = std::exp(fLogE[j + 1]);
      const double em = std::sqrt(e0 * e1);
      sum += Intensity(em, std::cos(t)) * (e1 - e0) * dOmega;
      fCdf[static_cast<size_t>(i) * nE + j] = sum;
    }
  }
  fTotal = sum;
  for (auto& x : fCdf) x /= sum;
}

void MuonFlux::Sample(double& theta, double& phi, double& eGeV) const {
  const int nE = static_cast<int>(fLogE.size()) - 1;
  const double r = G4UniformRand();
  const size_t k = std::lower_bound(fCdf.begin(), fCdf.end(), r) - fCdf.begin();
  const int i = static_cast<int>(k / nE), j = static_cast<int>(k % nE);
  // within the cell: uniform in cos(theta) (solid angle), uniform in log E
  const double c0 = std::cos(fTheta[i]), c1 = std::cos(fTheta[i + 1]);
  theta = std::acos(c0 + (c1 - c0) * G4UniformRand());
  eGeV = std::exp(fLogE[j] + (fLogE[j + 1] - fLogE[j]) * G4UniformRand());
  // uniform in the phi window; the default (fPhiMin = 0, fDPhi = 2*pi)
  // reproduces the old 2*pi*u draw exactly
  phi = fPhiMin + fDPhi * G4UniformRand();
}
