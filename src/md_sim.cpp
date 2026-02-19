#include "md_sim.hpp"

#include <algorithm>
#include <cmath>
#include <random>

MDSim::MDSim(SimParams p) { reset(p, 1); }

void MDSim::reset(SimParams p, uint32_t seed) {
  p_ = p;
  x_.assign(p_.n, {});
  v_.assign(p_.n, {});
  f_.assign(p_.n, {});
  next_.assign(p_.n, -1);

  // Initialize positions on a cubic lattice (with tiny jitter) to avoid
  // severe overlaps that can cause huge LJ forces and numeric blow-ups.
  std::mt19937 rng(seed);
  int nSide = std::max(1, (int)std::ceil(std::cbrt((double)p_.n)));
  float a = p_.boxL / (float)nSide;
  std::uniform_real_distribution<float> jitter(-0.05f * a, 0.05f * a);

  int idx = 0;
  for (int iz = 0; iz < nSide && idx < p_.n; ++iz) {
    for (int iy = 0; iy < nSide && idx < p_.n; ++iy) {
      for (int ix = 0; ix < nSide && idx < p_.n; ++ix) {
        x_[idx] = {
          (ix + 0.5f) * a + jitter(rng),
          (iy + 0.5f) * a + jitter(rng),
          (iz + 0.5f) * a + jitter(rng)
        };
        applyPBC(x_[idx]);
        ++idx;
      }
    }
  }

  // Initialize velocities from normal distribution, then zero total momentum
  std::normal_distribution<float> gauss(0.0f, 1.0f);
  Vec3 vcm{0, 0, 0};
  for (int i = 0; i < p_.n; ++i) {
    v_[i] = {gauss(rng), gauss(rng), gauss(rng)};
    vcm += v_[i];
  }
  vcm *= (1.0f / (float)p_.n);
  for (int i = 0; i < p_.n; ++i) v_[i] -= vcm;

  // Scale to target temperature
  updateTemperature();
  if (temperature_ > 1e-8f) {
    float s = std::sqrt(p_.targetTemp / temperature_);
    for (auto& vi : v_) vi *= s;
  }

  initCells();
  computeForces();
  updateTemperature();
}

void MDSim::initCells() {
  // Use cell size = cutoff*sigma (in reduced units sigma=1 unless changed)
  float rc = p_.cutoff * p_.sigma;
  cellSize_ = rc;
  nx_ = std::max(1, (int)std::floor(p_.boxL / cellSize_));
  ny_ = nx_;
  nz_ = nx_;

  // Adjust cell size to exactly partition box
  cellSize_ = p_.boxL / (float)nx_;
  head_.assign(nx_ * ny_ * nz_, -1);
}

static inline int wrapi(int a, int n) {
  a %= n;
  if (a < 0) a += n;
  return a;
}

void MDSim::buildCellList() {
  std::fill(head_.begin(), head_.end(), -1);
  std::fill(next_.begin(), next_.end(), -1);

  for (int i = 0; i < p_.n; ++i) {
    int cx = (int)std::floor(x_[i].x / cellSize_);
    int cy = (int)std::floor(x_[i].y / cellSize_);
    int cz = (int)std::floor(x_[i].z / cellSize_);

    cx = std::clamp(cx, 0, nx_ - 1);
    cy = std::clamp(cy, 0, ny_ - 1);
    cz = std::clamp(cz, 0, nz_ - 1);

    int cell = (cz * ny_ + cy) * nx_ + cx;
    next_[i] = head_[cell];
    head_[cell] = i;
  }
}

void MDSim::applyPBC(Vec3& r) {
  // Keep positions in [0, L)
  float L = p_.boxL;
  if (r.x >= L) r.x -= L * std::floor(r.x / L);
  if (r.y >= L) r.y -= L * std::floor(r.y / L);
  if (r.z >= L) r.z -= L * std::floor(r.z / L);
  if (r.x < 0) r.x += L * (1.0f + std::floor(-r.x / L));
  if (r.y < 0) r.y += L * (1.0f + std::floor(-r.y / L));
  if (r.z < 0) r.z += L * (1.0f + std::floor(-r.z / L));
  // after correction, still could be ==L due to float; clamp
  if (r.x >= L) r.x = std::nextafter(L, 0.0f);
  if (r.y >= L) r.y = std::nextafter(L, 0.0f);
  if (r.z >= L) r.z = std::nextafter(L, 0.0f);
}

Vec3 MDSim::minImage(const Vec3& dr) const {
  float L = p_.boxL;
  Vec3 out = dr;
  if (out.x > 0.5f * L) out.x -= L;
  if (out.x < -0.5f * L) out.x += L;
  if (out.y > 0.5f * L) out.y -= L;
  if (out.y < -0.5f * L) out.y += L;
  if (out.z > 0.5f * L) out.z -= L;
  if (out.z < -0.5f * L) out.z += L;
  return out;
}

void MDSim::computeForces() {
  buildCellList();

  std::fill(f_.begin(), f_.end(), Vec3{0, 0, 0});
  potentialEnergy_ = 0.0f;

  const float rc = p_.cutoff * p_.sigma;
  const float rc2 = rc * rc;
  const float invrc = 1.0f / rc;

  // Precompute energy shift so V(rc)=0 (common in MD)
  const float invrc2 = 1.0f / rc2;
  const float invrc6 = invrc2 * invrc2 * invrc2;
  const float invrc12 = invrc6 * invrc6;
  const float vshift = 4.0f * p_.epsilon * (invrc12 - invrc6);
  const float fscalar_rc = -24.0f * p_.epsilon * invrc * (2.0f * invrc12 - invrc6);
  const float dVdr_rc = -fscalar_rc;

  for (int cz = 0; cz < nz_; ++cz) {
    for (int cy = 0; cy < ny_; ++cy) {
      for (int cx = 0; cx < nx_; ++cx) {
        int c0 = (cz * ny_ + cy) * nx_ + cx;

        for (int i = head_[c0]; i != -1; i = next_[i]) {
          // Visit neighbor cells (including self)
          for (int dz = -1; dz <= 1; ++dz) {
            for (int dy = -1; dy <= 1; ++dy) {
              for (int dx = -1; dx <= 1; ++dx) {
                int nx = wrapi(cx + dx, this->nx_);
                int ny = wrapi(cy + dy, this->ny_);
                int nz = wrapi(cz + dz, this->nz_);
                int c1 = (nz * this->ny_ + ny) * this->nx_ + nx;

                for (int j = head_[c1]; j != -1; j = next_[j]) {
                  if (j <= i) continue; // avoid double count

                  Vec3 dr = minImage(x_[j] - x_[i]);
                  float r2 = dot(dr, dr);
                  if (r2 >= rc2) continue;
                  if (r2 < 1e-12f) continue;

                  float invr2 = 1.0f / r2;
                  float invr = std::sqrt(invr2);
                  float invr6 = invr2 * invr2 * invr2;
                  float invr12 = invr6 * invr6;

                  // Force-shifted LJ: force is continuous and exactly zero at rc.
                  float fmag = -24.0f * p_.epsilon * invr2 * (2.0f * invr12 - invr6) - fscalar_rc * invr;
                  Vec3 fij = dr * fmag;
                  f_[i] += fij;
                  f_[j] -= fij;

                  float r = std::sqrt(r2);
                  float vij = 4.0f * p_.epsilon * (invr12 - invr6) - vshift - (r - rc) * dVdr_rc;
                  potentialEnergy_ += vij;
                }
              }
            }
          }
        }
      }
    }
  }
}

void MDSim::updateTemperature() {
  // Reduced units: T = 2K/(3N)
  double K = 0.0;
  for (int i = 0; i < p_.n; ++i) {
    K += 0.5 * p_.mass * (double)dot(v_[i], v_[i]);
  }
  temperature_ = (float)((2.0 * K) / (3.0 * (double)p_.n));
}

void MDSim::applyThermostat() {
  if (!p_.thermostatEnabled) return;

  updateTemperature();
  if (temperature_ < 1e-8f) return;

  // Simple exponential relaxation towards target temperature.
  // Scale factor s computed from dT/dt = (T_target - T)/tau.
  float dt = p_.dt;
  float tau = std::max(1e-4f, p_.thermoTau);
  float T = temperature_;
  float Tt = std::max(1e-6f, p_.targetTemp);

  float Tnext = T + (dt / tau) * (Tt - T);
  Tnext = std::max(1e-6f, Tnext);

  float s = std::sqrt(Tnext / T);
  for (auto& vi : v_) vi *= s;

  temperature_ = Tnext;
}

void MDSim::step() {
  const float dt = p_.dt;
  const float invm = 1.0f / p_.mass;

  // Velocity Verlet:
  // x(t+dt) = x + v dt + 0.5 a dt^2
  // v(t+dt/2) = v + 0.5 a dt
  for (int i = 0; i < p_.n; ++i) {
    Vec3 a = f_[i] * invm;
    v_[i] += a * (0.5f * dt);
    x_[i] += v_[i] * dt;
    applyPBC(x_[i]);
  }

  computeForces();

  for (int i = 0; i < p_.n; ++i) {
    Vec3 a = f_[i] * invm;
    v_[i] += a * (0.5f * dt);
  }

  applyThermostat();
  updateTemperature();
}
