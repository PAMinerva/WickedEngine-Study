#pragma once
#include "WickedEngine.h"
#include "shaders/SnowCommon.h"
#include <array>
#include <vector>

namespace snow
{
using Vec = XMFLOAT3;
constexpr float pi = 3.14159265f;
constexpr float tau = 2 * pi;

inline Vec operator+(Vec a, Vec b)
{
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}

inline Vec operator-(Vec a, Vec b)
{
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}

inline Vec operator*(Vec a, float b)
{
    return {a.x * b, a.y * b, a.z * b};
}

inline Vec operator/(Vec a, float b)
{
    return a * (1 / b);
}

inline float dot(Vec a, Vec b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

inline Vec cross(Vec a, Vec b)
{
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

inline float length(Vec a)
{
    return std::sqrt(dot(a, a));
}

inline Vec unit(Vec a)
{
    return a / std::max(.00001f, length(a));
}

inline Vec flat(Vec a)
{
    return {a.x, 0, a.z};
}

inline float sat(float x)
{
    return std::clamp(x, 0.f, 1.f);
}

inline float smooth(float a, float b, float x)
{
    x = sat((x - a) / (b - a));
    return x * x * (3 - 2 * x);
}

template <class T> inline T mix(T a, T b, float t)
{
    return a + (b - a) * t;
}

inline XMFLOAT4 pack(Vec a, float b = 0)
{
    return {a.x, a.y, a.z, b};
}

inline Vec dir(float yaw)
{
    return {std::sin(yaw), 0, std::cos(yaw)};
}

inline float sq(float x)
{
    return x * x;
}

struct Random
{
    uint32_t state;

    float operator()()
    {
        state = state * 1664525u + 1013904223u;
        return float(state >> 8) * (1.f / 16777216.f);
    }

    float range(float a, float b) { return mix(a, b, (*this)()); }
};

struct Tree
{
    float x, z, height, reach;
    float load = 1, hit = -10;
};

// Reuse the same twig axes that generate the visible mesh. Each
// instance has its own load, while needles and snow share ten shapes.
struct Bough
{
    Vec origin;
    float angle, span, dip, weight, delay;
    int kind;
    float load = 1, previous = 1, released = -10, kick = 0;
    XMFLOAT2 pose(float now) const;
};

struct Canopy
{
    struct Twig
    {
        Vec start, middle, end, snow;
        float width;
    };
    static constexpr int kinds = 10;
    using Shape = std::array<Twig, 15>;
    std::array<Shape, kinds> forms{};
    struct Crown
    {
        size_t first = 0, end = 0;
        float reach = 0;
    };
    std::array<Crown, TREE_COUNT> crowns{};
    std::vector<Bough> limbs;
    void reset();
};

struct Ground
{
    std::array<Tree, TREE_COUNT> trees;
    static constexpr int size = 1024;
    std::vector<float> nearHeights, farHeights;
    float drifts = 1;
    Ground();
    void bake();
    float base(float x, float z) const;
    float height(float x, float z) const;

    float height(Vec p) const { return height(p.x, p.z); }

    Vec point(float x, float z) const { return {x, height(x, z), z}; }

    bool pick(Vec eye, Vec ray, Vec& hit) const;
};

struct Light
{
    float yaw, elevation, exposure, fog, night, overcast;
    Vec sun, sky, horizon, zenith;

    Vec direction() const { return dir(yaw) * cosf(elevation) + Vec(0, sinf(elevation), 0); }
};

constexpr int LIGHT_COUNT = 6;
extern const Light presets[LIGHT_COUNT];
extern const char* const presetNames[LIGHT_COUNT];
extern const char* const layerNames[LAYER_COUNT];

using Particle = SnowParticle;
static_assert(sizeof(Particle) == 48 && sizeof(SnowClod) == 80);

struct SnowProfile
{
    const char* name;
    float thickness;  // m of snow above the load-bearing ground
    float resistance; // fraction supported by the crust
};

enum SnowType
{
    FRESH,
    DEEP,
    PACKED,
    SNOW_TYPES
};

extern const SnowProfile profiles[SNOW_TYPES];

struct Simulation
{
    Ground ground;
    Canopy canopy;
    SnowType snowType = FRESH;

    const SnowProfile& profile() const { return profiles[snowType]; }

    float softness() const { return 1.f - profile().resistance; }

    float deep() const { return smooth(.20f, .57f, profile().thickness) * float(!nativeOnly) * layers[DEFORM]; }

    static constexpr float radius = .30f;
    static constexpr float strideRadius = .211f;
    static constexpr float limit = FIELD_SIZE * .5f - .65f;
    static constexpr size_t maxParticles = 32000;
    float time = 0, travelled = 0, fresh = 0, bury = 0, powderTime = 0;
    float wind = .65f, fall = .21f;

    struct Footfall
    {
        Vec position, direction;
        float pressure = 0, time = -10, powder = 0;
    };

    std::array<Footfall, 4> footfalls{};
    int nextFoot = 0;
    Vec pos{}, velocity{}, wake{}, powderCentre{};
    Vec impactPoint{}, impactVelocity{};
    float impactTime = -10, plunge = 0;
    XMFLOAT4 spin{};
    bool nativeOnly = false, touching = false, held = false, reset = true, resetAir = true, cleanBall = true;
    Vec goal{};
    std::array<float, LAYER_COUNT> layers;
    std::array<bool, LAYER_COUNT> enabled;
    Light light = presets[0], target = presets[0];
    int preset = 0;
    static constexpr uint32_t particleSeed = 7821, crustSeed = 29453, gritSeed = crustSeed ^ 0x857cbda1u;
    static constexpr float firstScuff = .014f;
    Random rnd{particleSeed}, crust{crustSeed}, grit{gritSeed};
    float nextSlice = 0, nextShove = 0, nextScuff[2]{firstScuff, firstScuff};
    std::vector<SnowClod> fragments;
    void scuff(Vec a, Vec b, int leg);
    void crumble(Vec p, Vec impulse, float radius, int state);
    void bootDebris(Vec at, float yaw, float strength, float depth, bool left);
    void rollDebris(Vec from, Vec to, float radius, float depth);
    void scatter(Vec top, Vec speed, float strength);
    Contacts strokes{};
    int count = 0;
    SnowLandings fallout{};
    uint32_t landingCount = 0;
    std::vector<Particle> particles;
    // Coarse collision memory. The visual map stays on the GPU.
    static constexpr int cells = 224;
    std::vector<float> packed;
    // A finer footprint cache stores sole depths in metres. Only contact
    // queries use it. The GPU remains authoritative for visible displacement.
    static constexpr int bootCells = 384;
    std::vector<float> compressed;
    int bootCell(Vec p) const;
    float sinkDepth(Vec p, float pressure = 1) const;
    Vec sole(Vec p, float pressure = 1) const;
    XMFLOAT2 soleSlope(Vec centre, float yaw) const;
    float plow(Vec start, Vec end, float radius, bool shin = false);
    void release(Vec p, float yaw, bool left, float speed);
    Simulation();
    void clear(bool repeatable = false);
    void setLight(int i, bool snap = false);
    void moveSun(float yaw, float elevation);
    void put(Vec p, Vec speed = {});
    void launch();
    void ballStep(float dt);
    Vec support(Vec p) const;
    void step(float dt);
    float sweepSupply(Vec start, Vec end, float radius, float depth);
    float roll(Vec start, Vec end, float r);
    Vec foot(Vec at, float yaw, bool left, float pressure = 1);
    void brush(Vec a, Vec b);
    void burst(Vec point, Vec speed, float strength, int count, float spread);
    struct Grip
    {
        Vec point{};
        size_t tree = TREE_COUNT;
        size_t branch = size_t(-1);
    };
    Grip handhold(Vec feet) const;
    bool canShake(size_t tree) const;
    bool unload(size_t tree, size_t branch = size_t(-1));
    void brushBranches(Vec base, float height, float radius, float speed);
    void shed(Bough& limb, float delay, float strength, const Vec* contact);
};
} // namespace snow
