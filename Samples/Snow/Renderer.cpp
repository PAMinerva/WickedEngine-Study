#include "Snow.h"
#include <ctime>

namespace snow
{
#if defined(__linux__)
static bool needsNvidiaWorkaround()
{
    auto* device = GetDevice();
    return device->GetShaderFormat() == ShaderFormat::SPIRV && device->GetVendorId() == 0x10de &&
           device->GetDriverDescription().find("620.85.02") != std::string::npos;
}
#endif

void Renderer::finishCompilation()
{
#if defined(__linux__)
    // This driver can keep optimizing after vkDeviceWaitIdle, then crash
    // inside gpucomp as the process exits. With Snow's workers and audio
    // stopped, look for a short quiet interval. This is a bounded heuristic,
    // not a Vulkan fence. It never runs during startup or rendering.
    if (!needsNvidiaWorkaround())
        return;

    std::clock_t last = std::clock();
    int quiet = 0;
    for (int i = 0; i < 400 && quiet < 3; ++i)
    {
        wi::helper::Sleep(25);
        const std::clock_t now = std::clock();
        if (now == std::clock_t(-1) || now < last)
            break;
        quiet = now - last < CLOCKS_PER_SEC / 400 ? quiet + 1 : 0;
        last = now;
    }
#endif
}

bool Renderer::prepareShaderCache()
{
#if defined(__linux__)
    // Wicked prewarms the path tracer even for RenderPath3D. On this driver
    // vkCreateComputePipelines aborts inside libnvidia-gpucomp for that kernel.
    // Keep Snow's raster-only replacement out of the regular shader cache.
    auto* device = GetDevice();
    if (!needsNvidiaWorkaround() || !device->CheckCapability(GraphicsDeviceCapability::RAYTRACING) ||
        wi::renderer::GetShaderDumpCount())
        return true;

    const std::string cache = wi::renderer::GetShaderPath() + "snow-raster/";
    wi::renderer::SetShaderPath(cache);
    const std::string binary = cache + "raytraceCS_rtapi.cso";
    printf("Snow: raster-only shader cache for %s\n", device->GetDriverDescription().c_str());
    if (wi::shadercompiler::IsShaderOutdated(binary))
    {
        wi::shadercompiler::CompilerInput input;
        input.format = ShaderFormat::SPIRV;
        input.stage = ShaderStage::CS;
        input.minshadermodel = ShaderModel::SM_6_5;
        input.shadersourcefilename = SNOW_SHADERS "rasterOnly.hlsl";
        wi::shadercompiler::CompilerOutput code;
        wi::shadercompiler::Compile(input, code);
        if (!code.IsValid() || !wi::shadercompiler::SaveShaderAndMetadata(binary, code))
        {
            fprintf(stderr, "Cannot prepare %s: %s\n", binary.c_str(), code.error_message.c_str());
            return false;
        }
    }
#endif
    return true;
}

static bool shader(Shader& output, ShaderStage stage, const char* file, const char* entry)
{
    auto* device = GetDevice();
    // Keep Snow's custom entry points alongside the stock shader cache.
    // The metadata also tracks common.hlsli and the shared C++/HLSL layout.
    const std::string binary =
        wi::renderer::GetShaderPath() + "snow/" SNOW_SHADER_KEY "/" + file + "_" + entry + ".cso";
    wi::vector<uint8_t> bytes;
    if (!wi::shadercompiler::IsShaderOutdated(binary) && wi::helper::FileRead(binary, bytes) && !bytes.empty()
        && device->CreateShader(stage, bytes.data(), bytes.size(), &output, entry))
    {
        device->SetName(&output, entry);
        return true;
    }
    wi::shadercompiler::CompilerInput input;
    input.format = device->GetShaderFormat();
    input.stage = stage;
    input.minshadermodel = ShaderModel::SM_6_0;
    input.entrypoint = entry;
    input.include_directories = {SNOW_SHADERS, SNOW_ENGINE_SOURCES "shaders/", SNOW_ENGINE_SOURCES};
    input.shadersourcefilename = SNOW_SHADERS + std::string(file) + ".hlsl";
    // Wicked stores shader dependencies relative to the cache directory.
    wi::helper::MakePathAbsolute(input.shadersourcefilename);
    for (auto& dir : input.include_directories)
        wi::helper::MakePathAbsolute(dir);
    wi::shadercompiler::CompilerOutput code;
    wi::shadercompiler::Compile(input, code);
    if (!code.error_message.empty())
        fprintf(stderr, "[%s] %s\n", entry, code.error_message.c_str());
    if (!code.IsValid() || !device->CreateShader(stage, code.shaderdata, code.shadersize, &output, entry))
    {
        fprintf(stderr, "Could not create %s/%s\n", file, entry);
        return false;
    }
    if (!wi::shadercompiler::SaveShaderAndMetadata(binary, code))
        fprintf(stderr, "Cannot cache %s\n", binary.c_str());
    device->SetName(&output, entry);
    return true;
}

bool Pipeline::load(const char* file, const char* vs, const char* ps, Mode mode)
{
    if (!shader(vertex, ShaderStage::VS, file, vs) || !shader(pixel, ShaderStage::PS, file, ps))
        return false;
    PipelineStateDesc desc;
    desc.vs = &vertex;
    desc.ps = &pixel;
    raster.depth_clip_enable = true;
    desc.rs = &raster;
    if (mode == opaque || mode == crystal)
    {
        depth.depth_enable = true;
        depth.depth_func = ComparisonFunc::GREATER_EQUAL;
        depth.depth_write_mask = mode == opaque ? DepthWriteMask::ALL : DepthWriteMask::ZERO;
    }
    desc.dss = &depth;
    auto& target = blend.render_target[0];
    target.blend_enable = mode == transparent || mode == additive || mode == crystal || mode == accumulation;
    if (mode == additive || mode == accumulation)
        target.src_blend = target.dest_blend = Blend::ONE;
    if (mode == accumulation)
        target.blend_op_alpha = BlendOp::MAX; // Restart settling even when many grains overlap.
    if (mode == transparent)
    {
        // Particles already contain their own defocus. Reduce the background
        // circle of confusion in proportion to the coverage of the sprite.
        target.src_blend_alpha = Blend::ZERO;
        target.dest_blend_alpha = Blend::INV_SRC_ALPHA;
    }
    desc.bs = &blend;
    return GetDevice()->CreatePipelineState(&desc, &state);
}

void Pipeline::bind(CommandList cmd) const
{
    GetDevice()->BindPipelineState(&state, cmd);
}

static void buffer(GPUBuffer& result, const void* bytes, size_t count, uint32_t stride, bool indices = false)
{
    if (!count)
        return;
    GPUBufferDesc desc;
    desc.size = count * stride;
    desc.stride = stride;
    desc.bind_flags = indices ? BindFlag::INDEX_BUFFER : BindFlag::SHADER_RESOURCE;
    if (!indices)
        desc.misc_flags = ResourceMiscFlag::BUFFER_STRUCTURED;
    if (!GetDevice()->CreateBuffer(&desc, bytes, &result))
        wilog_error("Snow buffer allocation failed");
}

void GpuMesh::upload(const Mesh& mesh)
{
    count = uint32_t(mesh.indices.size());
    copies = uint32_t(mesh.instances.size());
    buffer(vertices, mesh.vertices.data(), mesh.vertices.size(), sizeof(Vertex));
    buffer(indices, mesh.indices.data(), count, 4, true);
    buffer(instances, mesh.instances.data(), copies, sizeof(Instance));
}

void GpuMesh::draw(CommandList cmd, uint32_t limit) const
{
    auto* device = GetDevice();
    if (vertices.IsValid())
        device->BindResource(&vertices, 7, cmd);
    if (instances.IsValid())
        device->BindResource(&instances, 8, cmd);
    device->BindIndexBuffer(&indices, IndexBufferFormat::UINT32, 0, cmd);
    device->DrawIndexedInstanced(std::min(count, limit), std::max(1u, copies), 0, 0, 0, cmd);
}

static void texture(Texture& target, const char* name, int w, int h, Format format, BindFlag flag, int slices = 1,
                    const float* data = nullptr)
{
    TextureDesc desc;
    desc.width = std::max(1, w);
    desc.height = std::max(1, h);
    desc.depth = slices;
    desc.bind_flags = BindFlag::SHADER_RESOURCE | flag;
    desc.format = format;
    if (slices > 1)
        desc.type = TextureDesc::Type::TEXTURE_3D;
    auto* device = GetDevice();
    SubresourceData initial{};
    initial.data_ptr = data;
    initial.row_pitch = w * sizeof(float);
    bool ok = has_flag(flag, BindFlag::UNORDERED_ACCESS)
                  ? device->CreateTextureZeroed(&desc, &target)
                  : device->CreateTexture(&desc, data ? &initial : nullptr, &target);
    if (!ok)
        wilog_error("Snow texture allocation failed: %s", name);
    device->SetName(&target, name);
}

bool Renderer::init(Simulation& sim)
{
    wi::backlog::post("Snow shader set " SNOW_SHADER_KEY);
    const Ground& ground = sim.ground;
    using wi::texturehelper::GradientFlags;
    titleShade =
        wi::texturehelper::CreateGradientTexture(wi::texturehelper::GradientType::Circular, 128, 128, {.5f, .5f},
                                                 {1, .5f}, GradientFlags::Smoothstep | GradientFlags::Inverse);
    if (!titleShade.IsValid())
        return false;
    bool ok = true;
    ok &= shader(simulateFragments, ShaderStage::CS, "clods", "simulateCS");
    ok &= fragmentBeds.load("clods", "bedVS", "bedPS", Pipeline::accumulation);
    ok &= fragmentDraw.load("clods", "clodVS", "clodPS");
    ok &= fragmentShadows.load("clods", "clodDepthVS", "depthPS");
    ok &= shader(press, ShaderStage::CS, "field", "pressCS");
    ok &= shader(mobilise, ShaderStage::CS, "field", "mobiliseCS");
    ok &= shader(drift, ShaderStage::CS, "field", "driftCS");
    ok &= shader(settle, ShaderStage::CS, "field", "settleCS");
    ok &= shader(crumbleSurface, ShaderStage::CS, "field", "crumbleCS");
    ok &= shader(illuminate, ShaderStage::CS, "field", "lightCS");
    ok &= shader(scatter, ShaderStage::CS, "field", "bounceCS");
    ok &= shader(coat, ShaderStage::CS, "field", "coatCS");
    ok &= fallout.load("field", "landingVS", "landingPS", Pipeline::accumulation);
    ok &= shader(advect, ShaderStage::CS, "air", "advectCS");
    ok &= shader(deposit, ShaderStage::CS, "air", "depositCS");
    ok &= shader(flow, ShaderStage::CS, "air", "flowCS");
    ok &= shader(divergence, ShaderStage::CS, "air", "divergenceCS");
    ok &= shader(pressure, ShaderStage::CS, "air", "pressureCS");
    ok &= shader(project, ShaderStage::CS, "air", "projectCS");
    ok &= sky.load("world", "screenVS", "skyPS");
    ok &= terrain.load("ground", "terrainVS", "terrainPS");
    ok &= branches.load("world", "branchVS", "objectPS");
    ok &= objects.load("world", "objectVS", "objectPS");
    ok &= ball.load("world", "ballVS", "ballPS");
    ok &= shadows.load("world", "branchDepthVS", "shadowPS");
    ok &= trunkShadows.load("world", "trunkDepthVS", "shadowPS");
    ok &= forestShadows.load("world", "outerDepthVS", "outerShadowPS");
    ok &= ice.load("particles", "iceVS", "icePS", Pipeline::crystal);
    ok &= dust.load("particles", "dustVS", "flakePS", Pipeline::transparent);
    ok &= flakes.load("particles", "snowVS", "flakePS", Pipeline::transparent);
    ok &= sparkles.load("particles", "glintVS", "glintPS", Pipeline::additive);
    ok &= wind.load("particles", "streamVS", "flakePS", Pipeline::transparent);
    ok &= cloud.load("air", "screenVS", "cloudPS", Pipeline::fullscreen);
    ok &= combine.load("lens", "screenVS", "combinePS", Pipeline::fullscreen);
    ok &= downsample.load("lens", "screenVS", "blurPS", Pipeline::fullscreen);
    ok &= finish.load("lens", "screenVS", "finishPS", Pipeline::fullscreen);
    if (!ok)
        return false;

    SamplerDesc desc;
    desc.filter = Filter::MIN_MAG_MIP_LINEAR;
    GetDevice()->CreateSampler(&desc, &linear);
    desc.filter = Filter::ANISOTROPIC;
    desc.max_anisotropy = 8;
    desc.address_u = desc.address_v = TextureAddressMode::WRAP;
    GetDevice()->CreateSampler(&desc, &repeat);
    const char* maps[] = {SNOW_ASSETS "snow_02_diff_2k.jpg", SNOW_ASSETS "snow_02_disp_2k.jpg",
                          SNOW_ASSETS "snow_02_nor_dx_2k.jpg"};
    for (size_t i = 0; i < arraysize(maps); ++i)
    {
        snowMaps[i] = wi::resourcemanager::Load(maps[i]);
        if (!snowMaps[i].IsValid() || !snowMaps[i].GetTexture().IsValid())
        {
            wilog_error("Snow material could not be loaded: %s", maps[i]);
            return false;
        }
    }
    skyMap = wi::resourcemanager::Load(SNOW_ASSETS "WinterSky.hdr");
    if (!skyMap.IsValid() || !skyMap.GetTexture().IsValid())
        return false;
    needles = wi::resourcemanager::Load(SNOW_ASSETS "Spruce.png");
    if (!needles.IsValid() || !needles.GetTexture().IsValid())
        return false;
    shoots = wi::resourcemanager::Load(SNOW_ASSETS "Shoots.png");
    if (!shoots.IsValid() || !shoots.GetTexture().IsValid())
        return false;
    texture(fine, "Snow / drifts", ground.size, ground.size, Format::R32_FLOAT, BindFlag::NONE, 1,
            ground.nearHeights.data());
    texture(wide, "Snow / valley", ground.size, ground.size, Format::R32_FLOAT, BindFlag::NONE, 1,
            ground.farHeights.data());
    auto storage = BindFlag::UNORDERED_ACCESS;
    auto rgba = Format::R16G16B16A16_FLOAT;
    texture(mem[0], "Snow / displacement", resolution, resolution, rgba, storage);
    texture(mem[1], "Snow / contacts and surface", resolution, resolution, rgba, storage | BindFlag::RENDER_TARGET);
    texture(yielding, "Snow / collapsing crust", resolution, resolution, Format::R32_UINT, storage);
    for (auto& t : mobile)
        texture(t, "Snow / moving powder", resolution / 2, resolution / 2, rgba, storage);
    for (auto& c : coating)
        texture(c, "Snow / ball cover", 512, 256, Format::R16_FLOAT, storage);
    texture(light, "Snow / transmission", resolution / 2, resolution / 2, rgba, storage);
    texture(bounce, "Snow / cavity light", resolution / 2, resolution / 2, rgba, storage);
    texture(spruceDepth, "Snow / forest shadows", 3072, 2048, Format::D32_FLOAT, BindFlag::DEPTH_STENCIL);
    texture(forestDepth, "Snow / outer forest", 4096, 4096, Format::D16_UNORM, BindFlag::DEPTH_STENCIL);
    for (auto& a : air)
        texture(a, "Snow / velocity + powder", AIR_WIDTH, AIR_HEIGHT, rgba, storage, AIR_WIDTH);
    for (auto& t : potential)
        texture(t, "Snow / pressure", AIR_WIDTH, AIR_HEIGHT, Format::R16_FLOAT, storage, AIR_WIDTH);
    texture(trails, "Snow / entrained powder", AIR_WIDTH, AIR_HEIGHT, Format::R32_UINT, storage, AIR_WIDTH);
    texture(div, "Snow / divergence and curl", AIR_WIDTH, AIR_HEIGHT, rgba, storage, AIR_WIDTH);
    texture(fragmentDepth, "Snow / fragment shadows", resolution >= 2048 ? 3456 : 2048,
            resolution >= 2048 ? 1536 : 1024, Format::D16_UNORM, BindFlag::DEPTH_STENCIL);
    initFragments();
    buffer(particles, nullptr, Simulation::maxParticles, sizeof(Particle));
    Landscape geometry(ground, sim.canopy);
    poses.resize(sim.canopy.limbs.size());
    buffer(branchMotion, nullptr, poses.size(), sizeof(XMFLOAT2));
    if (!branchMotion.IsValid())
        return false;
    GetDevice()->SetName(&branchMotion, "Snow / branch load and bend");
    if (geometry.sphere.indices.empty() || geometry.forest.indices.empty() || geometry.farForest.indices.empty())
        return false;
    for (int i = 0; i < Landscape::kinds; ++i)
        boughs[i].upload(geometry.boughs[i]);
    trunks.upload(geometry.trunks);
    peaks.upload(geometry.peaks);
    sphere.upload(geometry.sphere);
    forest.upload(geometry.forest);
    farForest.upload(geometry.farForest);
    grid.count = uint32_t(geometry.grid.size());
    normalCount = geometry.normalCount;
    buffer(grid.indices, geometry.grid.data(), grid.count, 4, true);
    return true;
}

void Renderer::resize(Texture& depth)
{
    // The sample draws displaced geometry in RenderOpaqueCustom. Read the
    // actual DSV for soft intersections and DOF, not the prepass-only copy.
    TextureDesc ds = depth.desc;
    ds.bind_flags |= BindFlag::SHADER_RESOURCE;
    // Vulkan uses the creation layout in its sampled-image descriptor. The
    // main Z prepass expects an attachment, including on the very first frame.
    ds.layout = ResourceState::SHADER_RESOURCE;
    GetDevice()->CreateTexture(&ds, nullptr, &depth);
    auto cmd = GetDevice()->BeginCommandList();
    GetDevice()->Barrier(GPUBarrier::Image(&depth, ds.layout, ResourceState::DEPTHSTENCIL), cmd);
    GetDevice()->SetName(&depth, "Snow / main depth");
    int w = ds.width, h = ds.height;
    auto rt = BindFlag::RENDER_TARGET;
    auto rgba = Format::R16G16B16A16_FLOAT;
    texture(clouds, "Snow / scattered light", (w + 1) / 2, (h + 1) / 2, rgba, rt);
    texture(composite, "Snow / colour + CoC", w, h, rgba, rt);
    for (auto& g : glow)
    {
        w /= 4;
        h /= 4;
        texture(g, "Snow / bloom", w, h, Format::R11G11B10_FLOAT, rt);
    }
    texture(display, "Snow / display", ds.width, ds.height, Format::R8G8B8A8_UNORM,
            BindFlag::UNORDERED_ACCESS | BindFlag::RENDER_TARGET);
}

void Renderer::update(Simulation& s, const wi::scene::CameraComponent& cam, float dt, float focal, float aperture)
{
    Vec forward = unit(cam.At), right = unit(cross({0, 1, 0}, forward)), up = cross(forward, right);
    float tangent = tanf(cam.fov * .5f);
    frame.forwardDt = pack(forward, dt);
    frame.rightTan = pack(right, tangent * cam.width / cam.height);
    frame.upTan = pack(up, tangent);
    frame.eyeTime = pack(cam.Eye, s.time);
    frame.viewport = {cam.width, cam.height, 1 / cam.width, 1 / cam.height};
    XMStoreFloat4x4(&frame.viewProjection, cam.GetViewProjection());
    auto& l = s.light;
    Vec toSun = l.direction();
    frame.sunDir = pack(toSun, l.exposure);
    frame.sunlight = pack(l.sun, l.night);
    frame.skyLight = pack(l.sky, l.overcast);
    frame.horizon = pack(l.horizon, l.fog);
    frame.zenith = pack(l.zenith);
    Vec eye = toSun * 35 + Vec(0, 3.8f, 0);
    XMMATRIX m = XMMatrixLookAtLH(XMLoadFloat3(&eye), XMVectorSet(0, 3.8f, 0, 1), XMVectorSet(0, 1, 0, 0));
    XMStoreFloat4x4(&frame.lightMatrix, m * XMMatrixOrthographicLH(42, 26, 70, .01f));
    frame.ball = pack(s.pos, Simulation::radius);
    frame.spin = s.spin;
    frame.mantle = {s.profile().thickness, s.profile().resistance, s.deep(), 0};
    frame.weather = {s.wind, std::max(s.fall, s.fresh), s.travelled, s.fresh};
    float sunZ = dot(toSun, forward);
    frame.lens = {focal, aperture, sunZ > 0 ? .5f + .5f * dot(toSun, right) / (sunZ * frame.rightTan.w) : -5.f,
                  sunZ > 0 ? .5f - .5f * dot(toSun, up) / (sunZ * tangent) : -5.f};
    frame.field = {float(resolution), 1.f / resolution, FIELD_SIZE / resolution, s.bury >= .00055f ? s.bury : 0};
    if (frame.field.w > 0)
        s.bury = 0;
    Vec centre = cam.Eye + forward * std::min(2.48f, focal * .80f);
    frame.focus = {centre.x, centre.z, float(s.cleanBall), float(s.reset)};
    frame.motion = pack(s.velocity, length(s.velocity));
    s.cleanBall = false;
    coatIndex = 1 - coatIndex;
    float pitch = .036f;
    // A landing and a rolling ball can share the moving volume. Re-centre
    // immediately for a remote click, retaining existing intersecting voxels.
    airCentre = s.resetAir || length(airCentre - s.powderCentre) > 1.48f
                    ? s.powderCentre
                    : mix(airCentre, s.powderCentre, 1 - expf(-dt * 5.31f));
    for (size_t i = 0; i < s.footfalls.size(); ++i)
    {
        const auto& boot = s.footfalls[i];
        float age = s.time - boot.time;
        frame.bootSource[i] = pack(boot.position, age < .135f ? boot.powder : 0);
        frame.bootMotion[i] = pack(boot.direction, age);
    }
    Vec newBase = airCentre - Vec(AIR_WIDTH / 2, 19, AIR_WIDTH / 2) * pitch;
    newBase = {roundf(newBase.x / pitch) * pitch, roundf(newBase.y / pitch) * pitch, roundf(newBase.z / pitch) * pitch};
    frame.airOrigin = pack(newBase, pitch);
    frame.airShift = pack(s.resetAir ? Vec(256, 256, 256) : (newBase - airBase) / pitch, s.powderTime);
    s.resetAir = s.powderTime <= 0;
    frame.wake = pack(s.wake, 0);
    frame.impact = pack(s.impactPoint, s.time - s.impactTime);
    frame.incoming = pack(s.impactVelocity, s.plunge);
    airBase = newBase;

    for (int i = 0; i < 3; i++)
        frame.layers[i] = {s.layers[4 * i], s.layers[4 * i + 1], s.layers[4 * i + 2], s.layers[4 * i + 3]};
    shadowDirty = s.reset || std::abs(l.yaw - lastYaw) + std::abs(l.elevation - lastElevation) > .0005f
                  || std::abs(lastCover - s.layers[COVER]) > .026f;
    forestDirty = shadowDirty;
    for (int i = 0; i < TREE_COUNT; i++)
    {
        auto& t = s.ground.trees[i];
        float age = t.hit < 0 ? -1 : s.time - t.hit;
        // Keep the shadow in step with the branches as new snow accumulates
        // after a shedding event. Measure against the last rendered depth map.
        if ((age >= 0 && age < 2.1f) || std::abs(t.load - shadowLoad[i]) > .018f || (t.load == 1 && shadowLoad[i] != 1))
            shadowDirty = true;
        frame.treeState[i] = {t.load, age, t.x, t.z};
    }
    if (shadowDirty)
    {
        for (size_t i = 0; i < poses.size(); ++i)
            poses[i] = s.canopy.limbs[i].pose(s.time);
        lastYaw = l.yaw;
        lastElevation = l.elevation;
        lastCover = s.layers[COVER];
        for (int i = 0; i < TREE_COUNT; i++)
            shadowLoad[i] = s.ground.trees[i].load;
    }
    // Route the loose part of the displaced ridge into the surface layer.
    // Stop reading the old layer on reset, or after the last grains settle.
    const bool clearMobile = mobileTime <= 0 || s.nativeOnly || s.reset;
    if (clearMobile)
        mobileTime = 0;
    bool pushing = false;
    if (!s.nativeOnly && s.layers[DEFORM] > .01f && s.softness() > .25f)
    {
        for (int i = 0; i < s.count; ++i)
        {
            const auto& shape = s.strokes.shapes[i];
            pushing |= shape.a.w < 0 || shape.b.w > .000001f;
        }
    }
    // A short upper bound for running the pass. Local friction stops
    // each patch independently, including while the hiker keeps walking.
    mobileTime = pushing ? .13f : std::max(0.f, mobileTime - dt);
    // A donor must not cross more than one cell during a transport step.
    constexpr float maxSlideSpeed = 1.91f;
    const float pitchMobile = 2 * frame.field.z;
    mobileSteps = mobileTime > 0 ? std::max(1, int(ceilf(dt * maxSlideSpeed / pitchMobile))) : 0;
    // One release pass followed by one or more transport passes. All
    // consumers, including the powder volume, read the last output.
    mobileSource = mobileIndex;
    if (mobileSteps)
        mobileIndex = (mobileSource + 1 + mobileSteps) % 2;
    frame.bedMotion = {mobileSteps ? dt / mobileSteps : 0.f, float(clearMobile), pitchMobile, maxSlideSpeed};

    // Keep the field live through the last flight, contact transfer and
    // relaxation, including when both wind and snowfall have stopped.
    const bool disturbed = s.count || s.landingCount || mobileSteps;
    changeTime = !s.fragments.empty() ? 2.32f : std::max(changeTime - dt, disturbed ? .16f : 0.f);
    // A freshly cut slab can still be settling after lateral drift stops.
    if (s.count && s.deep() > .03f)
        changeTime = std::max(changeTime, .45f);
    fieldDirty = s.nativeOnly || shadowDirty || changeTime > 0 || frame.field.w > 0
                 || std::abs(lastDrifts - s.layers[DRIFTS]) > .001f || std::abs(lastDeform - s.layers[DEFORM]) > .001f;
    if (fieldDirty)
    {
        lastDrifts = s.layers[DRIFTS];
        lastDeform = s.layers[DEFORM];
    }
    // The reveal ring is set after update(). Check the previous frame
    // here to refresh the last patch when the ring disappears.
    surfaceDirty = fieldDirty || std::abs(lastGrain - s.layers[GRAIN]) > .001f || frame.revealRing.w == GRAIN;
    if (surfaceDirty)
        lastGrain = s.layers[GRAIN];
    // Even in dry, still weather the ball can cross a lip in mid-air.
    // Refresh its reflected shadow without disturbing a settled imprint.
    bounceDirty = surfaceDirty || length(s.pos - lastBounceBall) > .25f * frame.field.z;
    if (bounceDirty)
        lastBounceBall = s.pos;
    frame.stampInfo = {float(s.count), focal < 1.53f ? float(Landscape::macroLevels) : 0.f, float(s.nativeOnly),
                       resolution >= 2048 ? 1.f : .5f};
    // A dense shower mixes solid clods with translucent powder. Composite
    // the active sprites back to front in 6 cm slices. The simulation order
    // (including delayed releases) is independent of the camera.
    shower.clear();
    if (std::any_of(s.particles.begin(), s.particles.end(), [](const Particle& p) {
            return p.source != PARTICLE_GROUND;
        }))
    {
        std::array<uint32_t, 512> start{};
        auto slice = [&](const Particle& p) {
            return std::clamp(int(dot(p.pos - cam.Eye, forward) / .06f), 0, int(start.size()) - 1);
        };
        for (const auto& p : s.particles)
            if (p.age >= 0)
                ++start[slice(p)];
        uint32_t count = 0;
        for (auto it = start.rbegin(); it != start.rend(); ++it)
        {
            uint32_t size = *it;
            *it = count;
            count += size;
        }
        shower.resize(count);
        for (const auto& p : s.particles)
            if (p.age >= 0)
                shower[start[slice(p)]++] = p;
        particleCount = count;
    }
    else
        particleCount = uint32_t(s.particles.size());
    frame.wake.w = float(particleCount);
    if (s.reset || s.nativeOnly)
        firstFragment = fragmentCount = 0;
    uint32_t emit = s.nativeOnly ? 0u : uint32_t(s.fragments.size());
    uint32_t previousCount = fragmentCount;
    fragmentCount = std::min(uint32_t(CLOD_CAPACITY), fragmentCount + emit);
    frame.fragments = {float(fragmentCount), float(firstFragment), float(emit), float(previousCount)};
    firstFragment = (firstFragment + emit) % CLOD_CAPACITY;
}

static void viewport(CommandList cmd, const Texture& target)
{
    auto* d = GetDevice();
    Viewport vp;
    vp.width = float(target.desc.width);
    vp.height = float(target.desc.height);
    d->BindViewports(1, &vp, cmd);
    Rect area{0, 0, int(target.desc.width), int(target.desc.height)};
    d->BindScissorRects(1, &area, cmd);
}

void Renderer::setup(CommandList cmd, const Texture& bed) const
{
    auto* d = GetDevice();
    d->BindDynamicConstantBuffer(frame, 3, cmd);
    d->BindSampler(&linear, 0, cmd);
    d->BindSampler(&repeat, 1, cmd);
    for (int i = 0; i < 3; i++)
        d->BindResource(&snowMaps[i].GetTexture(), 12 + i, cmd);
    const GPUResource* maps[] = {&fine, &wide, &bed, &light, &spruceDepth, &air[0], &particles};
    d->BindResources(maps, 0, arraysize(maps), cmd);
}

static void dispatch(CommandList cmd, const Shader& shader, const Texture& output, int slot = 0)
{
    auto* d = GetDevice();
    d->Barrier(GPUBarrier::Image(&output, output.desc.layout, ResourceState::UNORDERED_ACCESS), cmd);
    d->BindComputeShader(&shader, cmd);
    d->BindUAV(&output, slot, cmd);
    int tile = output.desc.depth > 1 ? 4 : 8;
    d->Dispatch((output.desc.width + tile - 1) / tile, (output.desc.height + tile - 1) / tile,
                (output.desc.depth + tile - 1) / tile, cmd);
    d->Barrier(GPUBarrier::Image(&output, ResourceState::UNORDERED_ACCESS, output.desc.layout), cmd);
}

void Renderer::prepare(CommandList cmd, const Simulation& s, const GPUBuffer& offsets) const
{
    auto* d = GetDevice();
    setup(cmd, mem[0]);
    if (forestDirty)
    {
        d->EventBegin("Snow / outer forest shadows", cmd);
        auto rp = RenderPassImage::DepthStencil(&forestDepth, RenderPassImage::LoadOp::CLEAR,
                                                RenderPassImage::StoreOp::STORE, forestDepth.desc.layout,
                                                ResourceState::DEPTHSTENCIL, forestDepth.desc.layout);
        d->RenderPassBegin(&rp, 1, cmd);
        viewport(cmd, forestDepth);
        d->BindResource(&needles.GetTexture(), 11, cmd);
        forestShadows.bind(cmd);
        forest.draw(cmd);
        farForest.draw(cmd);
        d->RenderPassEnd(cmd);
        d->EventEnd(cmd);
    }
    if (shadowDirty)
    {
        d->EventBegin("Snow / forest shadows", cmd);
        d->Barrier(GPUBarrier::Buffer(&branchMotion, ResourceState::SHADER_RESOURCE, ResourceState::COPY_DST), cmd);
        d->UpdateBuffer(&branchMotion, poses.data(), cmd, poses.size() * sizeof(XMFLOAT2));
        d->Barrier(GPUBarrier::Buffer(&branchMotion, ResourceState::COPY_DST, ResourceState::SHADER_RESOURCE), cmd);
        auto rp = RenderPassImage::DepthStencil(&spruceDepth, RenderPassImage::LoadOp::CLEAR,
                                                RenderPassImage::StoreOp::STORE, spruceDepth.desc.layout,
                                                ResourceState::DEPTHSTENCIL, spruceDepth.desc.layout);
        d->RenderPassBegin(&rp, 1, cmd);
        viewport(cmd, spruceDepth);
        d->BindResource(&shoots.GetTexture(), 11, cmd);
        d->BindResource(&branchMotion, 9, cmd);
        shadows.bind(cmd);
        for (auto& mesh : boughs)
            mesh.draw(cmd);
        trunkShadows.bind(cmd);
        trunks.draw(cmd);
        d->RenderPassEnd(cmd);
        d->EventEnd(cmd);
    }
    d->EventBegin("Snow / simulation", cmd);
    if (particleCount)
    {
        d->Barrier(GPUBarrier::Buffer(&particles, ResourceState::SHADER_RESOURCE, ResourceState::COPY_DST), cmd);
        const auto& sprites = shower.empty() ? s.particles : shower;
        d->UpdateBuffer(&particles, sprites.data(), cmd, particleCount * sizeof(Particle));
        d->Barrier(GPUBarrier::Buffer(&particles, ResourceState::COPY_DST, ResourceState::SHADER_RESOURCE), cmd);
    }
    if (fieldDirty)
    {
        d->BindDynamicConstantBuffer(s.strokes, 4, cmd);
        d->Barrier(GPUBarrier::Buffer(&offsets, ResourceState::UNORDERED_ACCESS, ResourceState::SHADER_RESOURCE), cmd);
        d->BindResource(&offsets, 11, cmd);
        d->Barrier(GPUBarrier::Image(&yielding, yielding.desc.layout, ResourceState::UNORDERED_ACCESS), cmd);
        d->BindUAV(&yielding, 1, cmd);
        dispatch(cmd, press, mem[1]);
        d->Barrier(GPUBarrier::Image(&yielding, ResourceState::UNORDERED_ACCESS, yielding.desc.layout), cmd);
        d->Barrier(GPUBarrier::Buffer(&offsets, ResourceState::SHADER_RESOURCE, ResourceState::UNORDERED_ACCESS), cmd);
        if (mobileSteps)
        {
            int side = mobileSource;
            d->BindResource(&mem[1], 6, cmd);
            d->BindResource(&mobile[side], 7, cmd);
            dispatch(cmd, mobilise, mobile[side ^ 1]);
            d->BindResource(&particles, 6, cmd);
            d->BindResource(&mem[1], 2, cmd);
            for (int i = 0; i < mobileSteps; ++i)
            {
                side ^= 1;
                d->BindResource(&mobile[side], 7, cmd);
                dispatch(cmd, drift, mobile[side ^ 1]);
            }
            d->BindResource(&mem[0], 2, cmd);
        }
        if (s.landingCount || frame.fragments.w > 0)
        {
            // Only touch pixels under each landing. Hardware blending sums
            // overlapping deposits before the normal slope relaxation pass.
            d->RenderPassBegin(&mem[1], cmd, false);
            viewport(cmd, mem[1]);
            if (s.landingCount)
            {
                d->BindDynamicConstantBuffer(s.fallout, 5, cmd);
                fallout.bind(cmd);
                d->DrawInstanced(6, s.landingCount, 0, 0, cmd);
            }
            if (frame.fragments.w > 0)
            {
                // Capture first contact from the previous simulation step,
                // before this frame's emissions overwrite any ring slots.
                d->BindResource(&chunks, 8, cmd);
                fragmentBeds.bind(cmd);
                d->DrawInstanced(6, uint32_t(frame.fragments.w), 0, 0, cmd);
            }
            d->RenderPassEnd(cmd);
        }
        d->BindResource(&mem[1], 2, cmd);
        d->BindResource(&mobile[mobileIndex], 7, cmd);
        dispatch(cmd, settle, mem[0]);
        d->BindResource(&mem[0], 2, cmd);
    }
    // Reuse the contact buffer after settling. The visible loose layer
    // receives light and casts shadows but never feeds another impulse.
    const bool refresh = surfaceDirty || frame.revealRing.w == GRAIN;
    if (refresh)
        dispatch(cmd, crumbleSurface, mem[1]);
    if (bounceDirty || refresh)
    {
        d->BindResource(&mem[1], 2, cmd);
        if (refresh)
            dispatch(cmd, illuminate, light);
        dispatch(cmd, scatter, bounce);
        d->BindResource(&mem[0], 2, cmd);
    }
    if (fragmentCount)
        moveFragments(cmd, s);
    d->BindResource(&coating[1 - coatIndex], 15, cmd);
    dispatch(cmd, coat, coating[coatIndex], 1);
    if (frame.airShift.w > 0 || s.reset)
    {
        // MacCormack prediction is no longer needed once the injection
        // pass finishes. Reuse its volume for the divergence and curl.
        d->Barrier(GPUBarrier::Image(&trails, trails.desc.layout, ResourceState::UNORDERED_ACCESS), cmd);
        d->BindUAV(&trails, 2, cmd);
        // Keep the pressure warm start fixed in world space with the
        // velocity field when the volume follows an impact.
        d->Barrier(GPUBarrier::Image(&potential[1], potential[1].desc.layout, ResourceState::UNORDERED_ACCESS), cmd);
        d->BindResource(&potential[0], 12, cmd);
        d->BindUAV(&potential[1], 1, cmd);
        dispatch(cmd, advect, div);
        d->Barrier(GPUBarrier::Image(&potential[1], ResourceState::UNORDERED_ACCESS, potential[1].desc.layout), cmd);
        if (particleCount > 0)
        {
            d->Barrier(GPUBarrier::Memory(&trails), cmd);
            d->BindComputeShader(&deposit, cmd);
            d->Dispatch((particleCount + 63) / 64, 1, 1, cmd);
        }
        d->Barrier(GPUBarrier::Image(&trails, ResourceState::UNORDERED_ACCESS, trails.desc.layout), cmd);
        d->BindResource(&trails, 13, cmd);
        d->BindResource(&div, 11, cmd);
        d->BindResource(&mobile[mobileIndex], 7, cmd);
        dispatch(cmd, flow, air[1]);
        d->BindResource(&air[1], 5, cmd);
        dispatch(cmd, divergence, div);
        d->BindResource(&div, 11, cmd);
        for (int i = 0; i < 7; i++)
        {
            d->BindResource(&potential[1 - (i & 1)], 12, cmd);
            dispatch(cmd, pressure, potential[i & 1], 1);
        }
        d->BindResource(&potential[0], 12, cmd);
        dispatch(cmd, project, air[0]);
    }
    d->EventEnd(cmd);
}

void Renderer::draw(CommandList cmd) const
{
    auto* d = GetDevice();
    d->EventBegin("Snow / landscape", cmd);
    setup(cmd, mem[1]);
    d->BindResource(&coating[coatIndex], 15, cmd);
    d->BindResource(&forestDepth, 6, cmd);
    d->BindResource(&skyMap.GetTexture(), 10, cmd);
    ball.bind(cmd);
    sphere.draw(cmd);
    // The snow material uses the air volume slot until the next setup().
    d->BindResource(&bounce, 5, cmd);
    d->BindResource(&fragmentDepth, 11, cmd);
    if (fragmentCount)
        drawFragments(cmd, false);
    terrain.bind(cmd);
    grid.draw(cmd, frame.stampInfo.y > 0 ? grid.count : normalCount);
    if (frame.lens.x < .88f && frame.layers[GRAIN / 4].y > .01f)
    {
        ice.bind(cmd);
        d->DrawInstanced(18, 352 * 352, 0, 0, cmd);
    }
    d->BindResource(&shoots.GetTexture(), 11, cmd);
    d->BindResource(&branchMotion, 9, cmd);
    branches.bind(cmd);
    for (auto& branch : boughs)
        branch.draw(cmd);
    d->BindResource(&needles.GetTexture(), 11, cmd);
    objects.bind(cmd);
    trunks.draw(cmd);
    forest.draw(cmd);
    farForest.draw(cmd);
    peaks.draw(cmd);
    sky.bind(cmd);
    d->Draw(3, 0, cmd);
    d->EventEnd(cmd);
}

void Renderer::post(CommandList cmd, const Texture& scene, const Texture& depth, const Texture& meshDepth) const
{
    auto* d = GetDevice();
    d->EventBegin("Snow / powder and lens", cmd);
    d->Barrier(GPUBarrier::Image(&depth, ResourceState::DEPTHSTENCIL, ResourceState::SHADER_RESOURCE), cmd);
    setup(cmd, mem[1]);
    d->BindResource(&depth, 9, cmd);
    auto screen = [&](const Pipeline& p, const Texture& out, const Texture* source = nullptr) {
        if (source)
            d->BindResource(source, 10, cmd);
        d->RenderPassBegin(&out, cmd, true);
        viewport(cmd, out);
        p.bind(cmd);
        d->Draw(3, 0, cmd);
        d->RenderPassEnd(cmd);
    };
    screen(cloud, clouds);
    d->RenderPassBegin(&scene, cmd, false);
    viewport(cmd, scene);
    auto sprites = [&](const Pipeline& p, int count) {
        if (count > 0)
        {
            p.bind(cmd);
            d->DrawInstanced(6, count, 0, 0, cmd);
        }
    };
    if (frame.layers[1].z > .001f)
        sprites(sparkles, 65536 * (resolution >= 2048 ? 6 : 4));
    d->RenderPassEnd(cmd);
    d->BindResource(&clouds, 11, cmd);
    // The engine prepass contains the hiker, while the final depth also
    // contains snow and trees. Only shade exposed fragments of the hiker.
    d->Barrier(GPUBarrier::Image(&meshDepth, meshDepth.desc.layout, ResourceState::SHADER_RESOURCE), cmd);
    d->BindResource(&meshDepth, 7, cmd);
    screen(combine, composite, &scene);
    // Airborne fragments can be in front of, behind or inside the plume.
    // Sample its transmittance up to each particle instead of flattening
    // them all behind the half-resolution cloud image.
    d->RenderPassBegin(&composite, cmd, false);
    viewport(cmd, composite);
    if (frame.weather.x > .65f)
        sprites(wind, int(94600 * frame.layers[2].y * frame.stampInfo.w));
    sprites(dust, particleCount);
    sprites(flakes, int(68100 * frame.weather.y * frame.layers[2].x * frame.stampInfo.w));
    d->RenderPassEnd(cmd);
    d->Barrier(GPUBarrier::Image(&meshDepth, ResourceState::SHADER_RESOURCE, meshDepth.desc.layout), cmd);
    for (int i = 0; i < 3; i++)
    {
        screen(downsample, glow[i], i ? &glow[i - 1] : &composite);
        d->BindResource(&glow[i], 12 + i, cmd);
    }
    screen(finish, scene, &composite);
    d->Barrier(GPUBarrier::Image(&depth, ResourceState::SHADER_RESOURCE, ResourceState::DEPTHSTENCIL), cmd);
    wi::renderer::Postprocess_FXAA(scene, display, cmd);
    d->EventEnd(cmd);
}

void SnowPath::ResizeBuffers()
{
    wi::RenderPath3D::ResizeBuffers();
    snow.resize(depthBuffer_Main);
}

void SnowPath::RenderPrepassCustom(CommandList cmd) const
{
    snow.prepare(cmd, sim, scene->meshes.GetComponent(native.surface)->deformBuffer);
}

void SnowPath::RenderOpaqueCustom(CommandList cmd) const
{
    snow.draw(cmd);
}

void SnowPath::RenderPostprocessChain(CommandList cmd) const
{
    GetDevice()->Barrier(GPUBarrier::Aliasing(&rtPrimitiveID, &rtPostprocess), cmd);
    wi::renderer::BindCommonResources(cmd);
    snow.post(cmd, rtMain, depthBuffer_Main, depthBuffer_Copy);
    if (hud)
    {
        auto* device = GetDevice();
        device->RenderPassBegin(&snow.display, cmd, false);
        viewport(cmd, snow.display);
        wi::image::SetCanvas(*this);
        wi::font::SetCanvas(*this);
        overlay(cmd);
        device->RenderPassEnd(cmd);
    }
    lastPostprocessRT = &snow.display;
}
} // namespace snow
