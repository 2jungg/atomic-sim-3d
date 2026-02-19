#include "md_sim.hpp"

#include <raylib.h>

// rlgl is raylib's lower-level OpenGL-ish immediate layer
#include <rlgl.h>

#include <algorithm>
#include <cmath>
#include <cstdio>

static SimParams presetParams(int key) {
  SimParams p;
  p.dt = 0.0008f;
  p.cutoff = 2.5f;
  p.thermostatEnabled = true;
  p.targetTemp = 0.8f;
  p.thermoTau = 0.03f;

  // N presets
  if (key == 1) p.n = 1000;
  else if (key == 2) p.n = 5000;
  else p.n = 20000;

  // Box size: controls density rho = N / L^3.
  // Default chosen to be in a "liquid-ish" range for LJ.
  // You can tweak in runtime.
  float rho = 0.35f;
  p.boxL = std::cbrt((float)p.n / rho);
  return p;
}

static Vector3 v3(const Vec3& p) { return {p.x, p.y, p.z}; }

static Vector3 v3sub(Vector3 a, Vector3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static Vector3 v3add(Vector3 a, Vector3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static Vector3 v3mul(Vector3 a, float s) { return {a.x * s, a.y * s, a.z * s}; }
static float v3len(Vector3 a) { return std::sqrt(a.x*a.x + a.y*a.y + a.z*a.z); }
static Vector3 v3norm(Vector3 a) { float l = v3len(a); return (l > 1e-12f) ? v3mul(a, 1.0f/l) : Vector3{0,0,0}; }
static Vector3 v3cross(Vector3 a, Vector3 b) {
  return {a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x};
}

static void drawAtomsBillboardQuads(const MDSim& sim, const Camera3D& cam, Texture2D tex, Color tint, float radius) {
  const auto& x = sim.pos();

  // Camera basis for billboards
  Vector3 forward = v3norm(v3sub(cam.target, cam.position));
  Vector3 right = v3norm(v3cross(forward, cam.up));
  Vector3 up = v3cross(right, forward);

  rlDisableBackfaceCulling();
  rlEnableDepthTest();
  // Do not write depth for transparent billboard pixels (prevents visible quad boxes)
  rlDisableDepthMask();
  rlSetBlendMode(BLEND_ALPHA);

  rlSetTexture(tex.id);
  rlBegin(RL_QUADS);
  rlColor4ub(tint.r, tint.g, tint.b, tint.a);

  for (const auto& pi : x) {
    Vector3 p = v3(pi);
    Vector3 r = v3mul(right, radius);
    Vector3 u = v3mul(up, radius);

    Vector3 p00 = v3sub(v3sub(p, r), u);
    Vector3 p10 = v3add(v3sub(p, u), r);
    Vector3 p11 = v3add(v3add(p, r), u);
    Vector3 p01 = v3add(v3sub(p, r), u);

    // tex coords
    rlTexCoord2f(0.0f, 1.0f); rlVertex3f(p00.x, p00.y, p00.z);
    rlTexCoord2f(1.0f, 1.0f); rlVertex3f(p10.x, p10.y, p10.z);
    rlTexCoord2f(1.0f, 0.0f); rlVertex3f(p11.x, p11.y, p11.z);
    rlTexCoord2f(0.0f, 0.0f); rlVertex3f(p01.x, p01.y, p01.z);
  }

  rlEnd();
  rlSetTexture(0);
  rlEnableDepthMask();
}

int main() {
  SetConfigFlags(FLAG_MSAA_4X_HINT | FLAG_WINDOW_RESIZABLE);
  InitWindow(1280, 720, "atomic-sim-3d (LJ Molecular Dynamics)");
  SetTargetFPS(120);

  // Camera
  Camera3D cam{};
  cam.position = { 0.0f, 0.0f, 80.0f };
  cam.target = { 0.0f, 0.0f, 0.0f };
  cam.up = { 0.0f, 1.0f, 0.0f };
  cam.fovy = 60.0f;
  cam.projection = CAMERA_PERSPECTIVE;

  bool paused = false;
  bool showHelp = true;
  bool mouseCaptured = false;
  float camYaw = 0.0f;
  float camPitch = 0.0f;

  // Simple circular alpha texture for atoms
  Image img = GenImageColor(64, 64, {255, 255, 255, 0});
  // Draw a soft circle into alpha
  for (int y = 0; y < img.height; ++y) {
    for (int x = 0; x < img.width; ++x) {
      float dx = (x + 0.5f) - img.width * 0.5f;
      float dy = (y + 0.5f) - img.height * 0.5f;
      float r = std::sqrt(dx*dx + dy*dy) / (img.width * 0.5f);
      float a = 1.0f - r;
      if (a < 0.0f) a = 0.0f;
      // sharper edge
      a = a*a;
      Color c{255, 255, 255, (unsigned char)(255.0f * a)};
      ImageDrawPixel(&img, x, y, c);
    }
  }
  Texture2D atomTex = LoadTextureFromImage(img);
  UnloadImage(img);

  int preset = 1;
  SimParams params = presetParams(preset);
  MDSim sim(params);

  // Recenter camera to box
  auto recenterCam = [&]() {
    float L = params.boxL;
    cam.target = {L * 0.5f, L * 0.5f, L * 0.5f};
    cam.position = {L * 0.5f, L * 0.5f, L * 1.6f};
  };
  auto syncAnglesFromCamera = [&]() {
    Vector3 dir = v3norm(v3sub(cam.target, cam.position));
    camYaw = std::atan2(dir.x, dir.z);
    camPitch = std::asin(dir.y);
  };
  recenterCam();
  syncAnglesFromCamera();

  while (!WindowShouldClose()) {
    // FPS-style mouse capture while window is focused
    if (IsWindowFocused()) {
      if (!mouseCaptured) {
        DisableCursor();
        mouseCaptured = true;
      }
    } else {
      if (mouseCaptured) {
        EnableCursor();
        mouseCaptured = false;
      }
    }

    // Input
    if (IsKeyPressed(KEY_SPACE)) paused = !paused;
    if (IsKeyPressed(KEY_H)) showHelp = !showHelp;

    if (IsKeyPressed(KEY_ONE)) {
      preset = 1;
      params = presetParams(1);
      sim.reset(params, 1);
      recenterCam();
    }
    if (IsKeyPressed(KEY_TWO)) {
      preset = 2;
      params = presetParams(2);
      sim.reset(params, 1);
      recenterCam();
    }
    if (IsKeyPressed(KEY_THREE)) {
      preset = 3;
      params = presetParams(3);
      sim.reset(params, 1);
      recenterCam();
    }

    if (IsKeyPressed(KEY_T)) {
      params.thermostatEnabled = !params.thermostatEnabled;
      sim.setThermostatEnabled(params.thermostatEnabled);
    }

    // Temperature target control (no reinit; thermostat will relax to it)
    if (IsKeyDown(KEY_LEFT_BRACKET)) {
      params.targetTemp -= 0.8f * GetFrameTime();
      if (params.targetTemp < 0.05f) params.targetTemp = 0.05f;
      sim.setTargetTemp(params.targetTemp);
    }
    if (IsKeyDown(KEY_RIGHT_BRACKET)) {
      params.targetTemp += 0.8f * GetFrameTime();
      if (params.targetTemp > 5.0f) params.targetTemp = 5.0f;
      sim.setTargetTemp(params.targetTemp);
    }

    // Density/box size control (optional but useful for phase-like behavior)
    // '-' increases L (lower density), '=' decreases L (higher density)
    if (IsKeyDown(KEY_MINUS)) {
      params.boxL *= (1.0f + 0.4f * GetFrameTime());
      sim.reset(params, 1);
      recenterCam();
    }
    if (IsKeyDown(KEY_EQUAL)) {
      params.boxL *= (1.0f - 0.4f * GetFrameTime());
      if (params.boxL < 5.0f) params.boxL = 5.0f;
      sim.reset(params, 1);
      recenterCam();
    }

    if (IsKeyPressed(KEY_R)) {
      sim.reset(params, 1);
    }

    // Update camera (custom FPS style: movement follows view direction)
    if (mouseCaptured) {
      Vector2 md = GetMouseDelta();
      const float mouseSensitivity = 0.0022f;
      camYaw += md.x * mouseSensitivity;
      camPitch -= md.y * mouseSensitivity;
      const float pitchLimit = 1.45f;
      camPitch = std::clamp(camPitch, -pitchLimit, pitchLimit);

      Vector3 forward{
        std::sin(camYaw) * std::cos(camPitch),
        std::sin(camPitch),
        std::cos(camYaw) * std::cos(camPitch)
      };
      Vector3 forwardXZ = v3norm({forward.x, 0.0f, forward.z});
      if (v3len(forwardXZ) < 1e-6f) forwardXZ = {0.0f, 0.0f, 1.0f};
      Vector3 right = v3norm(v3cross(forwardXZ, {0.0f, 1.0f, 0.0f}));

      float moveSpeed = 10.0f;
      if (IsKeyDown(KEY_LEFT_SHIFT)) moveSpeed *= 3.0f;
      float moveStep = moveSpeed * GetFrameTime();

      if (IsKeyDown(KEY_W)) cam.position = v3add(cam.position, v3mul(forwardXZ, moveStep));
      if (IsKeyDown(KEY_S)) cam.position = v3sub(cam.position, v3mul(forwardXZ, moveStep));
      if (IsKeyDown(KEY_D)) cam.position = v3add(cam.position, v3mul(right, moveStep));
      if (IsKeyDown(KEY_A)) cam.position = v3sub(cam.position, v3mul(right, moveStep));
      if (IsKeyDown(KEY_E)) cam.position.y += moveStep;
      if (IsKeyDown(KEY_Q)) cam.position.y -= moveStep;

      cam.target = v3add(cam.position, forward);
      cam.up = {0.0f, 1.0f, 0.0f};
    }

    // Step simulation (multiple substeps per frame for stability/visual speed)
    if (!paused) {
      int substeps = 2;
      if (params.n >= 20000) substeps = 1;
      for (int k = 0; k < substeps; ++k) sim.step();
    }

    BeginDrawing();
    ClearBackground({10, 12, 16, 255});

    BeginMode3D(cam);

    // Box wireframe
    float L = params.boxL;
    DrawCubeWires({L*0.5f, L*0.5f, L*0.5f}, L, L, L, {70, 80, 90, 255});

    // Atoms (billboard quads)
    float radius = 0.15f;
    if (params.n <= 1000) radius = 0.22f;
    if (params.n >= 20000) radius = 0.12f;
    drawAtomsBillboardQuads(sim, cam, atomTex, {200, 220, 255, 200}, radius);

    EndMode3D();

    // HUD
    DrawRectangle(10, 10, 420, showHelp ? 190 : 90, Fade(BLACK, 0.45f));
    DrawText(TextFormat("Preset: %d (1k/5k/20k via 1/2/3)", preset), 20, 18, 18, RAYWHITE);
    DrawText(TextFormat("N = %d", params.n), 20, 40, 18, RAYWHITE);
    DrawText(TextFormat("Box L = %.2f (density ~ %.3f)", params.boxL, (float)params.n/(params.boxL*params.boxL*params.boxL)), 20, 62, 18, RAYWHITE);
    DrawText(TextFormat("Temp = %.3f (target %.2f)  Thermostat: %s", sim.temperature(), params.targetTemp, params.thermostatEnabled ? "ON" : "OFF"), 20, 84, 18, RAYWHITE);
    DrawText(TextFormat("FPS: %d", GetFPS()), 20, 106, 18, RAYWHITE);

    if (showHelp) {
      DrawText("Controls:", 20, 132, 18, {200, 220, 255, 255});
      DrawText("  SPACE: pause   R: reset init", 20, 154, 18, RAYWHITE);
      DrawText("  1/2/3: N preset (1k/5k/20k)", 20, 176, 18, RAYWHITE);
      DrawText("  [ / ]: target temperature", 20, 198, 18, RAYWHITE);
      DrawText("  - / =: box size (density) (reinit)", 20, 220, 18, RAYWHITE);
      DrawText("  Mouse+WASD(+Q/E): FPS camera (view-relative movement)", 20, 242, 18, RAYWHITE);
      DrawText("  H: toggle help", 20, 264, 18, RAYWHITE);
    }

    EndDrawing();
  }

  UnloadTexture(atomTex);
  CloseWindow();
  return 0;
}
