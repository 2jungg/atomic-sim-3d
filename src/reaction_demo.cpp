#include <raylib.h>

#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

struct P {
  Vector3 x{};
  Vector3 v{};
  int type = 0;      // 0 = A, 1 = B
  int bondedTo = -1; // one bond max (minimal demo)
};

static Vector3 vadd(Vector3 a, Vector3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static Vector3 vsub(Vector3 a, Vector3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static Vector3 vmul(Vector3 a, float s) { return {a.x * s, a.y * s, a.z * s}; }
static float vdot(Vector3 a, Vector3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static float vlen(Vector3 a) { return std::sqrt(vdot(a, a)); }

static void wrapPBC(Vector3& r, float L) {
  if (r.x < 0) r.x += L;
  if (r.y < 0) r.y += L;
  if (r.z < 0) r.z += L;
  if (r.x >= L) r.x -= L;
  if (r.y >= L) r.y -= L;
  if (r.z >= L) r.z -= L;
}

static Vector3 minImage(Vector3 dr, float L) {
  if (dr.x > 0.5f * L) dr.x -= L;
  if (dr.x < -0.5f * L) dr.x += L;
  if (dr.y > 0.5f * L) dr.y -= L;
  if (dr.y < -0.5f * L) dr.y += L;
  if (dr.z > 0.5f * L) dr.z -= L;
  if (dr.z < -0.5f * L) dr.z += L;
  return dr;
}

int main() {
  SetConfigFlags(FLAG_MSAA_4X_HINT | FLAG_WINDOW_RESIZABLE);
  InitWindow(1280, 720, "atomic-reaction-demo (A + B <-> AB)");
  SetTargetFPS(120);

  Camera3D cam{};
  cam.position = {22.0f, 22.0f, 38.0f};
  cam.target = {10.0f, 10.0f, 10.0f};
  cam.up = {0.0f, 1.0f, 0.0f};
  cam.fovy = 60.0f;
  cam.projection = CAMERA_PERSPECTIVE;

  const int n = 120;
  const float L = 20.0f;
  const float dt = 0.002f;
  const float mass = 1.0f;

  const float repelDist = 0.8f;
  const float repelK = 20.0f;
  const float bondK = 35.0f;
  const float bondR0 = 1.0f;
  const float bondMakeDist = 1.2f;
  const float bondBreakDist = 2.0f;
  const float thermoKeep = 0.9995f; // mild damping to stabilize demo

  std::mt19937 rng(1);
  std::uniform_real_distribution<float> uni(0.0f, L);
  std::normal_distribution<float> gauss(0.0f, 1.0f);

  std::vector<P> p(n);
  auto reset = [&]() {
    for (int i = 0; i < n; ++i) {
      p[i].x = {uni(rng), uni(rng), uni(rng)};
      p[i].v = {0.6f * gauss(rng), 0.6f * gauss(rng), 0.6f * gauss(rng)};
      p[i].type = (i < n / 2) ? 0 : 1;
      p[i].bondedTo = -1;
    }
  };
  reset();

  bool paused = false;
  while (!WindowShouldClose()) {
    if (IsKeyPressed(KEY_SPACE)) paused = !paused;
    if (IsKeyPressed(KEY_R)) reset();

    UpdateCamera(&cam, CAMERA_FREE);

    if (!paused) {
      std::vector<Vector3> f(n, {0, 0, 0});

      // Pair interactions and bond dynamics
      for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
          Vector3 dr = minImage(vsub(p[j].x, p[i].x), L);
          float r = vlen(dr);
          if (r < 1e-6f) continue;

          Vector3 dir = vmul(dr, 1.0f / r);
          bool bonded = (p[i].bondedTo == j && p[j].bondedTo == i);

          // short-range soft repulsion
          if (r < repelDist) {
            float fr = repelK * (repelDist - r);
            Vector3 ff = vmul(dir, fr);
            f[i] = vsub(f[i], ff);
            f[j] = vadd(f[j], ff);
          }

          // harmonic bond force
          if (bonded) {
            float fb = -bondK * (r - bondR0);
            Vector3 ff = vmul(dir, fb);
            f[i] = vsub(f[i], ff);
            f[j] = vadd(f[j], ff);

            if (r > bondBreakDist) {
              p[i].bondedTo = -1;
              p[j].bondedTo = -1;
            }
          } else {
            // Minimal reaction rule: A-B can bond if close enough and both free
            bool canReact = (p[i].type != p[j].type) && (p[i].bondedTo == -1) && (p[j].bondedTo == -1);
            if (canReact && r < bondMakeDist) {
              p[i].bondedTo = j;
              p[j].bondedTo = i;
            }
          }
        }
      }

      for (int i = 0; i < n; ++i) {
        p[i].v = vadd(p[i].v, vmul(f[i], dt / mass));
        p[i].v = vmul(p[i].v, thermoKeep);
        p[i].x = vadd(p[i].x, vmul(p[i].v, dt));
        wrapPBC(p[i].x, L);
      }
    }

    int bondCount = 0;
    for (int i = 0; i < n; ++i) if (p[i].bondedTo > i) ++bondCount;

    BeginDrawing();
    ClearBackground({12, 14, 20, 255});
    BeginMode3D(cam);

    DrawCubeWires({L * 0.5f, L * 0.5f, L * 0.5f}, L, L, L, {80, 90, 105, 255});

    // bonds
    for (int i = 0; i < n; ++i) {
      int j = p[i].bondedTo;
      if (j > i) {
        Vector3 dr = minImage(vsub(p[j].x, p[i].x), L);
        DrawLine3D(p[i].x, vadd(p[i].x, dr), {255, 220, 120, 220});
      }
    }

    // atoms
    for (int i = 0; i < n; ++i) {
      Color c = (p[i].type == 0) ? Color{120, 200, 255, 255} : Color{255, 130, 130, 255};
      DrawSphere(p[i].x, 0.22f, c);
    }

    EndMode3D();

    DrawRectangle(10, 10, 520, 130, Fade(BLACK, 0.45f));
    DrawText("atomic-reaction-demo: A + B <-> AB (minimal rule-based demo)", 20, 18, 18, RAYWHITE);
    DrawText(TextFormat("A atoms: %d   B atoms: %d   AB bonds: %d", n / 2, n / 2, bondCount), 20, 44, 18, RAYWHITE);
    DrawText("SPACE: pause  R: reset  Mouse+WASD: camera", 20, 70, 18, RAYWHITE);
    DrawText("Note: This is a simplified reaction demo, not quantum chemistry", 20, 96, 18, {220, 220, 160, 255});

    EndDrawing();
  }

  CloseWindow();
  return 0;
}
