#pragma once
#include "Landscape.h"

namespace snow
{
using namespace wi::graphics;

struct GpuMesh
{
    GPUBuffer vertices, indices, instances;
    uint32_t count = 0, copies = 0;
    void upload(const Mesh& mesh);
    void draw(CommandList cmd, uint32_t limit = UINT32_MAX) const;
};

struct Pipeline
{
    Shader vertex, pixel;
    RasterizerState raster;
    DepthStencilState depth;
    BlendState blend;
    PipelineState state;

    enum Mode
    {
        opaque,
        transparent,
        additive,
        accumulation,
        fullscreen,
        crystal
    };

    bool load(const char* file, const char* vs, const char* ps, Mode mode = opaque);
    void bind(CommandList cmd) const;
};

struct Renderer
{
    SnowFrame frame{};
    Sampler linear, repeat;
    wi::Resource snowMaps[3], needles, shoots, skyMap;
    Pipeline sky, terrain, branches, objects, ball, shadows, trunkShadows, forestShadows, ice;
    Pipeline fragmentDraw, fragmentShadows, fragmentBeds;
    Shader simulateFragments;
    GPUBuffer chunks;
    GpuMesh lumps;
    Texture fragmentDepth;
    uint32_t firstFragment = 0, fragmentCount = 0;
    void initFragments();
    void moveFragments(CommandList cmd, const Simulation& sim) const;
    void drawFragments(CommandList cmd, bool shadowPass) const;
    Pipeline fallout, dust, flakes, sparkles, wind, cloud, combine, downsample, finish;
    // Thin mobile layer on the bed, independent of airborne powder.
    Shader mobilise, drift;
    Texture mobile[2];
    float mobileTime = 0;
    int mobileSteps = 0, mobileSource = 0, mobileIndex = 0;
    Shader press, settle, crumbleSurface, illuminate, scatter, coat, advect, deposit, flow, divergence, pressure, project;
    // mem[0] persists between frames. mem[1] holds the contact pass,
    // then the visible crust after settlement.
    Texture fine, wide, mem[2], yielding, light, bounce, spruceDepth, forestDepth;
    Texture air[2], div, trails, potential[2], coating[2];
    int coatIndex = 0;
    Texture clouds, composite, glow[3], display, titleShade;
    GpuMesh boughs[Landscape::kinds], trunks, forest, farForest, peaks, sphere, grid;
    GPUBuffer particles, branchMotion;
    std::vector<XMFLOAT2> poses;
    std::vector<Particle> shower;
    int resolution = 2048;
    bool shadowDirty = true, fieldDirty = true, surfaceDirty = true, forestDirty = true, bounceDirty = true;
    Vec airBase{}, airCentre{}, lastBounceBall{};
    uint32_t normalCount = 0;
    float changeTime = 0, lastYaw = 10, lastElevation = 10;
    float lastCover = 0, lastDrifts = 0, lastDeform = 0, lastGrain = 0;
    std::array<float, TREE_COUNT> shadowLoad{};
    uint32_t particleCount = 0;
    static bool prepareShaderCache();
    static void finishCompilation();
    bool init(Simulation& sim);
    void resize(Texture& depth);
    void update(Simulation& sim, const wi::scene::CameraComponent& cam, float dt, float focal, float aperture);
    void setup(CommandList cmd, const Texture& bed) const;
    void prepare(CommandList cmd, const Simulation& sim, const GPUBuffer& offsets) const;
    void draw(CommandList cmd) const;
    void post(CommandList cmd, const Texture& scene, const Texture& depth, const Texture& meshDepth) const;
};
} // namespace snow
