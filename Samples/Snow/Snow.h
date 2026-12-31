#pragma once
#include "Renderer.h"

namespace snow
{
enum class Route
{
    manual,
    stroll,
    orbit,
    shade,
    boughs,
    jump
};

struct Options
{
    int width = 1440, height = 810, frames = 0, shot = 0, light = 0, stride = 1, first = 1;
    SnowType type = FRESH;
    Route route = Route::manual;
    bool feet = false;
    float step = 0, snowfall = -1, wind = -1;
    bool hidden = false, smoke = false, native = false, showUI = false, showHelp = false, walk = false, tree = false,
         shake = false, compact = false, tour = false, drop = false, slow = false;

    bool live() const { return !hidden || smoke; }

    std::string capture, sequence, raw;
};

struct Camera
{
    Vec look{-.32f, .74f, .25f};
    float yaw = -.56f, pitch = -.015f, distance = 3.61f, fov = .838f;
    float focus = 3.6f, aperture = .006f;

    Vec eye() const { return look - dir(yaw) * (distance * cosf(pitch)) + Vec(0, distance * sinf(pitch), 0); }

    void aim(Vec from, Vec to, float degrees);
    void valley(float u);
};

struct Walker
{
    wi::ecs::Entity root = wi::ecs::INVALID_ENTITY;
    wi::ecs::Entity torso{}, head{}, thigh[2]{}, shin[2]{}, boot[2]{}, arm[2]{}, sleeve[2]{};
    bool active = false, grounded = true;
    float powder[2]{};
    float powderFlux = 0; // speed through undisturbed powder, m/s
    Vec position{}, feet[2]{}, planted[2]{}, velocity{};
    float yaw = 0, phase = 0, speed = 0, above = 0, vertical = 0, gait = 0, landingAge = 1, clearance = 0;
    struct Reach
    {
        Simulation::Grip grip;
        float age = 1, angle = 0;
    } reach;
    size_t shake(const Simulation& sim);
    bool load(wi::scene::Scene& scene);
    void spawn(Simulation& sim, Vec start, float heading);
    void update(wi::scene::Scene& scene, Simulation& sim, float dt, Vec motion, bool jump);
};

struct NativeSnow
{
    wi::ecs::Entity surface{};
    std::array<wi::ecs::Entity, 13> colliders{};
    std::array<float, 10> expires{};
    bool reset = false;
    bool create(wi::scene::Scene& scene, const Ground& ground);
    void update(wi::scene::Scene& scene, const Simulation& sim, const Walker& actor);
};

struct SnowPath : wi::RenderPath3D
{
    explicit SnowPath(const Options& options) : options(options) {}

    Options options;
    Simulation sim;
    NativeSnow native;
    Walker walker;
    Camera view;
    Renderer snow;
    wi::ecs::Entity sun{};
    static constexpr float throwInterval = 11.f;
    int frames = 0, shot = 0, selected = DEFORM;
    float elapsed = 0, nextDrop = 0, caption = 0, tourTime = 0, hint = 7, previousClick = -100;
    float grabDepth = 0, tourStepTime = 0, tourFraction = 0, frameMs = 0;
    float sweepTime = -1, sweepScale = 1;
    Vec sweepPosition{};
    int sweepIndex = -1;

    enum TourStage
    {
        intro = -2,
        terrain,
        hike = LAYER_COUNT,
        firm,
        wade,
        spruce,
        lane,
        sky,
        finale
    };

    static constexpr float tourLength = 66.50f;

    struct
    {
        SnowType type{};
        bool feet = false, native = false;
    } beforeTour;

    int stage = -1;
    bool failed = false, help = false, loop = true, followLaunch = false, tour = false, paused = false, hud = true,
         stats = false;
    bool demoJump = false, slow = false, feetView = false;
    float playbackRate = 1;
    int tourStep = 0;
    Vec demoMotion{};
    std::string notice;
    enum class Gesture
    {
        idle,
        orbit,
        sun,
        draw,
        stroke,
        ball
    } gesture = Gesture::idle;
    bool nextLeft = false;
    Vec strokeStart{}, lastBoot{}, grabOffset{}, throwSpeed{};
    XMFLOAT2 click{}, lastPointer{};
    void Load() override;
    void Update(float dt) override;
    void ResizeBuffers() override;
    void RenderPrepassCustom(CommandList cmd) const override;
    void RenderOpaqueCustom(CommandList cmd) const override;
    void RenderPostprocessChain(CommandList cmd) const override;

    struct Panel
    {
        float scale, width, height, x, y;
        explicit Panel(const SnowPath& path);
        int hit(XMFLOAT4 pointer) const;
        static constexpr int effectX = 425, effectY = 111, effectWidth = 316, lineHeight = 24;
    };

    void overlay(CommandList cmd) const;
    void message(const std::string& text);
    void cancelGesture();
    void pointer(float dt);
    void tourMode(bool value);
    void reveal(int index, Vec pos, float scale = 1.f);
    void throwAtTree();
    void drop();
    void dropView(float progress);
    void trail();
    void cycleSnow();
    void walkCamera(bool detail);
    Vec followTarget() const;
    float boughStop() const;
    void restart(bool automatic = false);
    void footprint(Vec pos);
    void adjustWind(float delta);
    void setLayer(int index, bool on);
    void inputs(float dt);
    void moveCamera(float dt);
    void selectShot(int n);
    Route route = Route::manual;
    float routeTime = 0;
    void walk(bool value, Route mode = Route::manual);
    static Vec strollMotion(float t);
    void playTour(float dt);
};
} // namespace snow
