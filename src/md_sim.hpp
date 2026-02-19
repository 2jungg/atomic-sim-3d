#pragma once

#include <cstdint>
#include <vector>

struct Vec3 {
  float x{0}, y{0}, z{0};
  Vec3() = default;
  Vec3(float x_, float y_, float z_) : x(x_), y(y_), z(z_) {}

  Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
  Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
  Vec3 operator*(float s) const { return {x * s, y * s, z * s}; }
  Vec3 operator/(float s) const { return {x / s, y / s, z / s}; }
  Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
  Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
  Vec3& operator*=(float s) { x *= s; y *= s; z *= s; return *this; }
};

inline float dot(const Vec3& a, const Vec3& b) { return a.x*b.x + a.y*b.y + a.z*b.z; }

struct SimParams {
  int32_t n = 1000;
  float boxL = 35.0f;          // simulation box length
  float dt = 0.0025f;

  // Lennard-Jones reduced units (sigma=1, epsilon=1, m=1)
  float sigma = 1.0f;
  float epsilon = 1.0f;
  float mass = 1.0f;

  float cutoff = 2.5f;         // in units of sigma

  // Thermostat
  bool thermostatEnabled = true;
  float targetTemp = 1.0f;     // reduced temperature
  float thermoTau = 0.1f;      // relaxation time (smaller = more aggressive)
};

class MDSim {
public:
  explicit MDSim(SimParams p);

  void reset(SimParams p, uint32_t seed = 1);
  void step();

  // Runtime tweaks (do not reinitialize)
  void setTargetTemp(float t) { p_.targetTemp = t; }
  void setThermostatEnabled(bool on) { p_.thermostatEnabled = on; }

  const SimParams& params() const { return p_; }
  const std::vector<Vec3>& pos() const { return x_; }

  float temperature() const { return temperature_; }
  float potentialEnergy() const { return potentialEnergy_; }

private:
  SimParams p_;
  std::vector<Vec3> x_, v_, f_;

  // cell list
  int nx_{0}, ny_{0}, nz_{0};
  float cellSize_{0};
  std::vector<int32_t> head_; // head index per cell
  std::vector<int32_t> next_; // next index per particle

  float temperature_{0};
  float potentialEnergy_{0};

  void initCells();
  void buildCellList();
  void computeForces();
  void applyPBC(Vec3& r);
  Vec3 minImage(const Vec3& dr) const;
  void updateTemperature();
  void applyThermostat();
};
