#include "Simulation.h"

namespace snow
{
// Presets are in scene-linear light. Keep the low sun aligned with the opening
// between the two stands of spruces, also when the camera orbits the clearing.
const Light presets[LIGHT_COUNT] = {
    {-.859f,
     .100f,
     .989f,
     .00480f,
     0,
     0,
     {6.78f, 4.43f, 2.36f},
     {.154f, .181f, .316f},
     {1.19f, 1.08f, 1.27f},
     {.099f, .164f, .38f}},
    {-.59f,
     .61f,
     .60f,
     .0038f,
     0,
     0,
     {4.9f, 4.7f, 4.55f},
     {.28f, .47f, .82f},
     {1.24f, 1.55f, 1.9f},
     {.07f, .22f, .58f}},
    {-.873f,
     .041f,
     1.26f,
     .008f,
     0,
     0,
     {6.3f, 2.14f, .86f},
     {.136f, .12f, .235f},
     {1.42f, .60f, .44f},
     {.083f, .073f, .198f}},
    {-.77f,
     .345f,
     1.10f,
     .008f,
     1,
     0,
     {.36f, .59f, 1.05f},
     {.022f, .041f, .097f},
     {.069f, .105f, .186f},
     {.007f, .014f, .043f}},
    {-.85f, .25f, .89f, .093f, 0, 1, {.46f, .49f, .55f}, {.68f, .78f, .94f}, {1.2f, 1.31f, 1.48f}, {.58f, .66f, .84f}},
    {-.926f,
     .412f,
     .721f,
     .0095f,
     0,
     .32f,
     {1.85f, 1.813f, 1.7945f},
     {.559845f, .618475f, .7436f},
     {1.44f, 1.55f, 1.82f},
     {.43f, .58f, .78f}},
};
const SnowProfile profiles[SNOW_TYPES] = {
    {"Fresh snow", .178f, .12f},
    {"Deep snow", .676f, .083f},
    {"Packed snow", .164f, .84f},
};
const char* const presetNames[] = {"Golden hour", "Noon", "Sunset", "Moonlight", "Blizzard", "Overcast"};
const char* const layerNames[] = {"Skylight",         "Snowdrifts",   "Snow cover",   "Deformation",
                                  "Light scattering", "Ice crystals", "Sparkle",      "Airborne powder",
                                  "Snowfall",         "Blowing snow", "Track refill", "Ice halo"};

static float hash(int x, int z)
{
    uint32_t v = uint32_t(x) * 73856093u ^ uint32_t(z) * 19349663u;
    v ^= v >> 16;
    v *= 0x7feb352du;
    v ^= v >> 15;
    v *= 0x846ca68bu;
    v ^= v >> 16;
    return (v >> 8) * (2.f / 16777216.f) - 1;
}

static float wave(float x, float z)
{
    int i = int(floorf(x)), j = int(floorf(z));
    float u = smooth(0, 1, x - i), v = smooth(0, 1, z - j);
    return mix(mix(hash(i, j), hash(i + 1, j), u), mix(hash(i, j + 1), hash(i + 1, j + 1), u), v);
}

static float hills(float x, float z)
{
    return .66f * wave(x, z) + .23f * wave(1.63f * x - 1.29f * z + 18, 1.29f * x + 1.63f * z - 34)
           + .11f * wave(x * 4.3f + 17, z * 4.3f + 2);
}

Ground::Ground()
    : trees{{{-7.91f, 9.76f, 9.24f, 2.68f},
             {-16.39f, 9.72f, 6.81f, 1.82f},
             {-8.41f, 2.07f, 10.2f, 2.28f},
             {-12.6f, 6, 8.4f, 1.9f},
             {6.25f, 5.9f, 10.4f, 2.4f},
             {9.4f, 3.8f, 6.4f, 1.6f},
             {-1.82f, 12.7f, 7.21f, 2.02f},
             {-.96f, 14.4f, 5.41f, 1.52f},
             {-5.6f, -8.4f, 9, 2.2f},
             {6.6f, -8.6f, 8, 2},
             {-5.57f, 8.73f, 8.26f, 2.16f},
             {-4.35f, 10.8f, 10.08f, 2.48f},
             {-13.6f, 2.6f, 10, 2.1f},
             {-4.8f, -11.2f, 6.4f, 1.65f},
             {7.4f, -3.95f, 6.6f, 1.45f},
             {-8.3f, -1.18f, 8.7f, 2.19f},
             {-6.57f, 13.04f, 9.21f, 2.34f},
             {-4.91f, 16.64f, 9.58f, 2.45f},
             {-10.34f, 1.32f, 9.3f, 2.32f}}}
{
}

static float land(float x, float z)
{
    float along = -.766f * x + .643f * z, across = .643f * x + .766f * z;
    float d = std::sqrt(x * x + z * z);
    return -7.5f * smooth(11, 49, along) + 2.6f * smooth(8, 40, std::abs(across)) + 2.2f * smooth(9, 40, -along)
           + (hills(x / 17 + 60, z / 17 + 60) * 2.5f + .42f * hills(x * .33f, z * .33f)) * smooth(9, 25, d);
}

static float bank(float x, float z, float cx, float cz, float width, float depth, float slope, float high)
{
    float u = x - cx;
    if (std::abs(u) > 2.35f * width)
        return 0;
    float v = z - cz - u * slope - .24f * sinf(.93f * u + cx) - .12f * wave(u, cz);
    // Wind rounds off thin lips more readily than tall, sheltered banks.
    float side = v > 0 ? expf(-sq(v / depth)) : smooth(0, 1, 1 + v / (.132f + 1.58f * high));
    return high * side * expf(-1.32f * sq(u / width)) * (.92f + .18f * wave(u * .77f, 3));
}

float Ground::base(float x, float z) const
{
    float u = .93f * x - .37f * z, v = .37f * x + .93f * z;
    float dist = std::sqrt(x * x + z * z);
    float rim = smooth(1.7f, 5.5f, dist);
    float n = hills(u * .155f + 3.1f, v * .205f + 18.3f);
    float h = .205f + .225f * hills(u * .155f + 3.1f - .62f * n, v * .205f + 18.3f);
    h += (.045f + .14f * rim) * hills(u * .35f + 14, v * .49f + 3);
    h += .016f * hills(u * 1.1f + 7, v * 1.9f - 7);
    float texture = hills(u * 8.53f + n - 2.4f * h, v * 12.62f + h * 2.6f);
    h += (.0026f + .0013f * wave(u * 1.63f, v * 1.08f)) * texture;
    float sheet = h * 3.1f + 1.6f * hills(u * .34f + n, v * .9f + n) + .095f * wave(u * 1.3f, v * 3.8f);
    float f = sheet - floorf(sheet);
    h += rim * .053f * (smooth(.62f, .99f, f) - smooth(0, .68f, f)) * smooth(-.2f, .35f, n);
    h += bank(x, z, .5f, 2.9f, 3.45f, 1.48f, .10f, .68f) + bank(x, z, -5.2f, -1.6f, 1.9f, 1.1f, -.42f, .29f);
    h += bank(x, z, 2.9f, -1.15f, 1.8f, .91f, .52f, .29f) + bank(x, z, -1.2f, 6.35f, 5.2f, 2.2f, -.12f, .72f);
    h += bank(x, z, 1.1f, -4.7f, 3.3f, 1.35f, -.2f, .42f);
    h += .036f * expf(-sq((x - 1.73f) / 1.42f) - sq((z + 1.79f - .28f * n) / .64f));
    // Deeper, broken drifts at the edge for the third-person traversal.
    h += .31f * smooth(3.4f, 7.7f, dist) * hills(x * 1.21f + 3, z * 1.08f);
    for (const Tree& t : trees)
    {
        float a = x - t.x, b = z - t.z, s = .24f + .053f * t.height;
        if (a * a + b * b > sq(4 * s))
            continue;
        float d = sqrtf(a * a + b * b) / s;
        float windward = smooth(.6f, -.9f, (.93f * a - .37f * b) / (d * s + .01f));
        h -= .205f * expf(-sq(std::max(0.f, d - .83f) / .58f)) * (.28f + .9f * windward);
        h += .115f * expf(-sq((d - 1.75f) / .57f)) + .081f * hills(x * 4, z * 4) * smooth(3.8f, 1, d);
    }
    return h + land(x, z);
}

void Ground::bake()
{
    nearHeights.resize(size * size);
    farHeights.resize(size * size);
    wi::jobsystem::context ctx;
    wi::jobsystem::Dispatch(ctx, size, 4, [this](wi::jobsystem::JobArgs job) {
        int j = job.jobIndex;
        for (int i = 0; i < size; ++i)
        {
            float x = (i + .5f) / size - .5f, z = (j + .5f) / size - .5f;
            nearHeights[j * size + i] = base(x * FIELD_SIZE, z * FIELD_SIZE);
            farHeights[j * size + i] = base(x * LAND_SIZE, z * LAND_SIZE);
        }
    });
    wi::jobsystem::Wait(ctx);
}

float Ground::height(float x, float z) const
{
    auto sample = [&](const std::vector<float>& data, float span) {
        float u = std::clamp((x / span + .5f) * size - .5f, 0.f, size - 1.001f);
        float v = std::clamp((z / span + .5f) * size - .5f, 0.f, size - 1.001f);
        int k = int(u) + int(v) * size;
        return mix(mix(data[k], data[k + 1], u - int(u)), mix(data[k + size], data[k + size + 1], u - int(u)),
                   v - int(v));
    };
    float border = smooth(FIELD_SIZE * .5f - .55f, FIELD_SIZE * .5f - .02f, std::max(std::abs(x), std::abs(z)));
    float h = border >= 1 ? sample(farHeights, LAND_SIZE)
                          : mix(sample(nearHeights, FIELD_SIZE), sample(farHeights, LAND_SIZE), border);
    return mix(land(x, z), h, drifts);
}

bool Ground::pick(Vec eye, Vec ray, Vec& hit) const
{
    float t = .015f;
    for (int i = 0; i < 320 && t < 36; ++i)
    {
        Vec p = eye + ray * t;
        float h = p.y - height(p);
        if (h < .001f)
        {
            hit = point(p.x, p.z);
            return std::max(std::abs(p.x), std::abs(p.z)) < Simulation::limit + .3f;
        }
        t += std::clamp(h * .43f, .004f, .18f);
    }
    return false;
}

Simulation::Simulation() : packed(cells * cells), compressed(bootCells * bootCells)
{
    enabled.fill(true);
    layers.fill(1);
    particles.reserve(maxParticles);
    fragments.reserve(1024);
}

void Simulation::clear(bool repeatable)
{
    if (repeatable)
    {
        rnd.state = particleSeed;
        crust.state = crustSeed;
        grit.state = gritSeed;
    }
    count = 0;
    landingCount = 0;
    particles.clear();
    fragments.clear();
    nextSlice = 0;
    reset = resetAir = cleanBall = true;
    fresh = bury = powderTime = 0;
    footfalls = {};
    nextFoot = 0;
    plunge = 0;
    impactTime = -10;
    std::fill(packed.begin(), packed.end(), 0);
    std::fill(compressed.begin(), compressed.end(), 0);
    nextShove = 0;
    nextScuff[0] = nextScuff[1] = firstScuff;
    canopy.reset();
    for (auto& t : ground.trees)
    {
        t.load = 1;
        t.hit = -10;
    }
}

void Simulation::setLight(int i, bool snap)
{
    preset = i;
    target = presets[i];
    if (snap)
        light = target;
    wind = i == 4 ? 8.6f : .65f;
    fall = i == 4 ? 1.f : (i == 0 ? .39f : .25f);
}

void Simulation::moveSun(float yaw, float elevation)
{
    float t = std::clamp(elevation, .025f, 1.42f);
    const auto& a = t < presets[0].elevation ? presets[2] : presets[0];
    const auto& b = t < presets[0].elevation ? presets[0] : presets[1];
    float s = smooth(a.elevation, b.elevation, t);
    target = {yaw,
              t,
              mix(a.exposure, b.exposure, s),
              mix(a.fog, b.fog, s),
              0,
              0,
              mix(a.sun, b.sun, s),
              mix(a.sky, b.sky, s),
              mix(a.horizon, b.horizon, s),
              mix(a.zenith, b.zenith, s)};
    preset = -1;
}

void Simulation::put(Vec p, Vec speed)
{
    plunge = 0;
    impactTime = -10;
    pos = powderCentre = p;
    nextSlice = 0;
    velocity = speed;
    held = false;
    touching = false;
    cleanBall = resetAir = true;
    powderTime = 0;
    XMStoreFloat4(&spin, XMQuaternionRotationRollPitchYaw(.13f, .39f, -.26f));
}

void Simulation::launch()
{
    put(ground.point(-3.32f, .92f) + Vec(0, .91f, 0), {4.67f, -.36f, -1.47f});
    XMStoreFloat4(&spin, XMQuaternionRotationRollPitchYaw(-.605f, .39f, -.485f));
}

// Estimate the loose fraction just ahead of a swept contact. Use the
// existing CPU support grid so the ball and boots also read each other's
// tracks. The small forward offset avoids sampling the same cell twice
// simply because the renderer generated a shorter time step.
float Simulation::sweepSupply(Vec a, Vec b, float width, float depth)
{
    Vec delta = flat(b - a);
    float travel = length(delta);
    if (nativeOnly || travel < .00004f || depth < .004f)
        return 1.f;
    constexpr float pitch = FIELD_SIZE / bootCells;
    Vec forward = delta / travel;
    Vec side = cross({0, 1, 0}, forward);
    int slices = 1 + int(travel / (.68f * pitch));
    float material = 0;
    for (int j = 0; j < slices; ++j)
    {
        Vec p = a + delta * ((j + .5f) / slices) + forward * (1.69f * pitch);
        for (int i = -2; i <= 2; ++i)
        {
            float t = i * .29f;
            float prior = compressed[bootCell(p + side * (width * t))];
            material += sat(1 - prior / (depth * (1 - t * t)));
        }
    }
    // Record a parabolic cross section only up to the centreline. The
    // undisturbed wedge in front will be measured by the next segment.
    int ribs = std::max(1, int(ceilf(width / (.59f * pitch))));
    for (int j = 1; j <= slices; ++j)
    {
        Vec p = a + delta * (float(j) / slices);
        for (int i = -ribs; i <= ribs; ++i)
        {
            float t = float(i) / ribs;
            float& d = compressed[bootCell(p + side * (width * t))];
            d = std::max(d, depth * (1 - t * t));
        }
    }
    return sat(material / (slices * 5));
}

float Simulation::roll(Vec a, Vec b, float r)
{
    if (count == STAMP_CAPACITY || layers[DEFORM] < .01f)
        return 0;
    float depth = std::max(0.f, ground.height(b) - b.y + r);
    float mouth = sqrtf(std::max(.0f, sq(r) - sq(std::max(0.f, r - depth))));
    float supply = sweepSupply(a, b, mouth, depth);
    float pile = depth * length(flat(b - a)) / (2 * r) * .18f + std::max(0.f, a.y - b.y) * .225f;
    strokes.shapes[count++] = {pack(a, r), pack(b, pile * (.075f + .93f * softness()) * supply)};
    if (supply > .16f)
        rollDebris(a, b, r, depth * supply);
    return supply;
}

Vec Simulation::support(Vec p) const
{
    // Reconstruct the floor of a previously rolled furrow from the sparse
    // contact samples used by the ball. A boot should not hang above the
    // bottom, or sink a second full step into snow already packed hard.
    constexpr float pitch = FIELD_SIZE / cells;
    float x = p.x / pitch + cells * .5f - .5f, z = p.z / pitch + cells * .5f - .5f;
    float extra = 0;
    for (int j = std::max(0, int(z) - 3); j <= std::min(cells - 1, int(z) + 3); ++j)
        for (int i = std::max(0, int(x) - 3); i <= std::min(cells - 1, int(x) + 3); ++i)
        {
            float depth = packed[i + j * cells];
            if (depth < .05f)
                continue;
            float offset = sq((i - x) * pitch) + sq((j - z) * pitch);
            float sag = radius - sqrtf(std::max(0.f, radius * radius - offset));
            extra = std::max(extra, depth - .053f - sag);
        }
    p.y = ground.height(p) - extra * layers[DEFORM] * (nativeOnly ? .36f : 1.f);
    return p;
}

int Simulation::bootCell(Vec p) const
{
    const float inv = bootCells / FIELD_SIZE;
    int x = std::clamp(int(p.x * inv + bootCells * .5f), 0, bootCells - 1);
    int z = std::clamp(int(p.z * inv + bootCells * .5f), 0, bootCells - 1);
    return x + bootCells * z;
}

float Simulation::sinkDepth(Vec p, float pressure) const
{
    // Wind-scoured hollows, drifts and the harder layer beneath them set a
    // local limit. Spreading the load over packed snow resists a second step.
    const SnowProfile& cover = profile();
    float drift = 1 + .132f * hills(p.x * .64f + 32, p.z * .57f) + .09f * wave(p.z * 1.37f, p.x * 1.07f);
    drift += .072f * smooth(.31f, .73f, ground.height(p));
    float layer = std::min(.697f, cover.thickness * drift);
    float compression = std::min(.88f, .076f + .643f * softness() + deep() * .046f);
    float load = std::clamp(1 + .46f * (pressure - 1), .53f, 1.31f);
    float target = layer * std::min(.94f, compression * load);
    return nativeOnly ? std::min(.10f, target) : target;
}

Vec Simulation::sole(Vec p, float pressure) const
{
    float previous = compressed[bootCell(p)];
    float surface = ground.height(p);
    float duress = std::max(0.f, surface - support(p).y);
    float sink = std::max(sinkDepth(p, pressure), std::max(previous, duress > .01f ? duress + .042f : 0.f));
    return {p.x, surface - std::min(.522f, sink) * layers[DEFORM], p.z};
}

// A boot averages the slope under its sole. The crust carries a tilted
// sole while deep powder yields towards a level bearing surface.
XMFLOAT2 Simulation::soleSlope(Vec centre, float yaw) const
{
    const float compliance = .37f + .56f * profile().resistance;
    auto gradient = [&](Vec axis, float span) {
        float rise = ground.height(centre + axis * span) - ground.height(centre - axis * span);
        return std::clamp(compliance * rise / (2 * span), -.42f, .42f);
    };
    return {gradient(dir(yaw + pi * .5f), .062f), gradient(dir(yaw), .137f)};
}

Vec Simulation::foot(Vec at, float yaw, bool left, float pressure)
{
    Vec base = ground.point(at.x, at.z);
    const Vec forward = dir(yaw);
    at = sole(at, pressure);
    const float old = std::max(compressed[bootCell(at)], base.y - support(at).y);
    const float depth = base.y - at.y;
    float free = sat(1 - old / std::max(.01f, depth));
    float loose = sat(softness() * 1.13f) * (.064f + .936f * free);
    if (count < STAMP_CAPACITY && layers[DEFORM] > .01f)
    {
        XMFLOAT2 slope = soleSlope(at, yaw);
        strokes.shapes[count++] = {pack(at, left ? -2.f : -1.f), {slope.x, loose, slope.y, yaw}};
        int centre = bootCell(at);
        for (int j = -4; j <= 4; ++j)
            for (int i = -4; i <= 4; ++i)
            {
                int index = centre + j * bootCells + i;
                if (index < 0 || index >= int(compressed.size()))
                    continue;
                Vec offset = Vec(float(i), 0, float(j)) * (FIELD_SIZE / bootCells);
                float longitudinal = dot(forward, offset);
                float d = length(offset - forward * std::clamp(longitudinal, -.108f, .116f));
                if (d < .097f)
                    compressed[index] = std::max(compressed[index], depth * smooth(.097f, .056f, d));
            }
    }
    // The impact still exists even on a packed footprint where there is
    // almost no loose powder to eject. Keep contact and spray independent.
    float impulse = pressure * (.83f + deep() * .39f) * loose;
    if (layers[DEFORM] < .01f || layers[POWDER] < .01f || loose < .078f)
        impulse = 0;
    footfalls[nextFoot] = {base, forward, pressure, time, impulse};
    nextFoot = (nextFoot + 1) % int(footfalls.size());
    if (impulse <= 0)
        return at;
    bootDebris(base, yaw, pressure * loose, depth * loose, left);
    powderTime = std::max(powderTime, 1.56f);
    powderCentre = base;
    // A walking boot mostly compresses the snow. A landing after a jump
    // releases a taller fan of crystals from the new compression front.
    float eject = mix(.36f, .56f, smooth(1.05f, 1.53f, pressure)) * impulse;
    burst(base + Vec(0, .011f, 0), forward * .67f, eject, int(195 * impulse), .108f + .044f * deep());
    return at;
}

void Simulation::release(Vec p, float yaw, bool left, float speed)
{
    if (speed < .27f || layers[DEFORM] < .01f || layers[POWDER] < .01f || nativeOnly)
        return;
    Vec front = dir(yaw);
    Vec out = dir(yaw + (left ? -1 : 1) * pi * .5f);
    Vec toe = p + front * .156f + out * .047f;
    float pressure = (.54f + .26f * deep() + .22f * sat(speed * .38f)) * softness();
    const auto& last = footfalls[(nextFoot + footfalls.size() - 2) % footfalls.size()];
    if (length(flat(last.position - p)) < .105f)
        pressure *= sat(last.powder * 1.3f);
    toe.y = ground.height(toe) + .012f;
    burst(toe, front * -.68f + out * .43f, .42f * pressure, int(115 * pressure), .066f);
    // Powder reaches the lip but solid pieces leave the rising boot.
    // In a deep trench the walls arrest their rearward flight.
    const float buried = deep() * smooth(.14f, .36f, toe.y - p.y);
    toe.y = mix(toe.y, p.y + .114f, buried);
    for (int n = int(3.7f * pressure); n > 0; --n)
    {
        Vec v = front * (crust.range(-1.64f, .52f) * (1 - .76f * buried)) + out * crust.range(-.21f, .66f);
        v.y = crust.range(.81f, 2.38f) * (1 - .44f * buried);
        crumble(toe + dir(crust() * tau) * .046f, v * pressure, crust.range(.007f, .023f) * pressure, CLOD_EJECTED);
    }
}

// Return the length of the fresh part of the sweep for the shin plume.
float Simulation::plow(Vec a, Vec b, float r, bool shin)
{
    if (count == STAMP_CAPACITY || nativeOnly || deep() < .03f)
        return 0;
    float travel = length(flat(b - a));
    float plunge = std::max(0.f, a.y - b.y);
    float depth = ground.height(b) - b.y;
    if (depth < .06f || travel + plunge < .00004f || travel > .87f)
        return 0;
    float swept = travel / (2 * r);
    float supply = shin ? 1.f : sweepSupply(a, b, r, depth);
    float share = (depth * swept * .129f + plunge * .16f) * (shin ? .27f : supply);
    strokes.shapes[count++] = {pack(a, -3.f - r), pack(b, share)};
    if (shin || supply < .16f || layers[POWDER] < .01f || travel < .00004f)
        return 0;
    Vec axis = flat(b - a) / travel;
    while (nextShove <= travel)
    {
        Vec at = mix(a, b, nextShove / travel);
        // Breaks are spaced by travel, not by frame. A little of each
        // pocket stays on the lip. The rest falls down its inner face.
        nextShove += crust.range(.041f, .131f);
        Vec outward = cross({0, 1, 0}, axis) * (crust() < .5f ? -1.f : 1.f);
        Vec crest = at + outward * (r + .038f) + axis * .062f;
        crest.y = ground.height(crest) + .009f;
        const float size = crust.range(.041f, .071f) * smooth(.055f, .23f, depth) * sqrtf(supply);
        const float retained = crust.range(.41f, .74f);
        crumble(crest, outward * -1.f, size * std::cbrt(retained), CLOD_SHOULDER);

        // Allocate by volume. Some breaks start at the front corner of
        // the advancing boot, others remain near the supporting foot.
        int pieces = int(crust.range(1.71f, 4.43f));
        float shareLeft = 1 - retained;
        for (int n = pieces; n > 0; --n)
        {
            const bool outer = n == pieces && n > 1;
            float fraction = n == 1 ? shareLeft
                                    : shareLeft / n * (outer ? crust.range(.86f, 1.63f) : crust.range(.52f, 1.44f));
            shareLeft -= fraction;
            float angle = n == 1 && crust() < .58f ? crust.range(.69f, 1.47f) : crust.range(-.31f, .22f);
            Vec normal = outward * cosf(angle) + axis * sinf(angle);
            Vec p = at + normal * (r + .038f) + axis * crust.range(.008f, .069f);
            // The outside piece has a little more support under it.
            Vec inward = normal * -1.f;
            inward.y = outer ? -1.f : 0.f;
            crumble(p, inward, size * std::cbrt(fraction), CLOD_RAVEL);
        }
        burst(crest, axis * .23f + outward * .14f + Vec(0, .48f, 0), .45f * supply, int(51 * supply), .063f);
    }
    nextShove -= travel;
    return travel * supply * smooth(.10f, .34f, depth);
}

void Simulation::brush(Vec a, Vec b)
{
    const float lift = .137f - std::min(.127f, profile().thickness * softness() * .59f);
    a.y += lift;
    b.y += lift;
    float supply = roll(a, b, .137f);
    burst(b, unit(b - a) * .4f, .47f * softness() * supply, int(73 * softness() * supply), .12f);
}

void Simulation::burst(Vec p, Vec speed, float strength, int amount, float spread)
{
    if (layers[POWDER] < .01f)
        return;
    amount = std::min(amount, int(maxParticles - particles.size()));
    for (int i = 0; i < amount; ++i)
    {
        float angle = rnd() * tau;
        Vec radial = dir(angle);
        float r = spread * sqrtf(rnd());
        float bulk = rnd(), type = bulk < .07f ? 2.f : (bulk < .091f ? 1.f : 0.f);
        float size =
            type == 2 ? rnd.range(.048f, .176f) : (type == 1 ? rnd.range(.0023f, .015f) : rnd.range(.00041f, .0028f));
        Vec start = p + radial * r;
        Vec v = speed * (.16f + .48f * rnd()) + radial * (strength * rnd.range(.24f, 2.4f));
        start.y += .024f + rnd() * .044f;
        v.y += strength * (type == 2 ? rnd.range(.18f, 1.91f) : rnd.range(.34f, 5.04f));
        particles.push_back({start, size, v, 0, rnd.range(.46f, 1.28f), rnd(), type, PARTICLE_GROUND});
    }
}

void Simulation::ballStep(float dt)
{
    Vec prev = pos;
    int x = int((pos.x / FIELD_SIZE + .5f) * cells), z = int((pos.z / FIELD_SIZE + .5f) * cells);
    int index = std::clamp(x, 1, cells - 2) + std::clamp(z, 1, cells - 2) * cells;
    float depth = ground.height(pos) - pos.y + radius;
    const float maxSink = std::min(.31f, profile().thickness * (.34f + 1.2f * softness()));
    const float rest = std::min(.243f, .01236f + profile().thickness * softness());
    float sink = mix(.006f, std::max(rest, packed[index]), layers[DEFORM]);
    if (held)
    {
        velocity = (goal - pos) * 13.f;
        if (length(velocity) > 9)
            velocity = unit(velocity) * 9;
    }
    else
    {
        velocity.y -= 9.81f * dt;
        if (depth > 0)
        {
            velocity.y += std::min(70.f, 9.81f * sq(depth / sink)) * dt;
            velocity.y *= expf(-17 * dt * sat(depth / sink));
            Vec h = flat(velocity);
            float speed = length(h), resistance = 1 - .70f * sat(packed[index] / sink);
            velocity =
                velocity
                - unit(h)
                      * std::min(speed,
                                 (.40f + speed * (.30f + 1.83f * depth / radius * resistance + .54f * deep())) * dt);
            float d = .10f;
            Vec slope = Vec(ground.height(pos.x + d, pos.z) - ground.height(pos.x - d, pos.z), 0,
                            ground.height(pos.x, pos.z + d) - ground.height(pos.x, pos.z - d))
                        / (2 * d);
            velocity = velocity - unit(slope) * (std::max(0.f, length(slope) - .13f) * dt * 6.6f);
        }
    }
    pos = pos + velocity * dt;
    for (float* c : {&pos.x, &pos.z})
    {
        if (std::abs(*c) > limit)
        {
            *c = std::clamp(*c, -limit, limit);
            (c == &pos.x ? velocity.x : velocity.z) *= -.32f;
        }
    }
    for (size_t i = 0; i < ground.trees.size(); ++i)
    {
        auto& tree = ground.trees[i];
        Vec offset = flat(pos) - Vec(tree.x, 0, tree.z);
        float dist = length(offset);
        if (dist > radius + .175f)
            continue;
        Vec n = dist > .0001f ? offset / dist : Vec(1, 0, 0);
        pos = pos + n * (radius + .175f - dist);
        float impulse = -dot(velocity, n);
        if (impulse > .72f)
            unload(i);
        velocity = velocity + n * (1.46f * std::max(0.f, impulse));
    }
    float surface = ground.height(pos);
    float minY = surface + radius - mix(.012f, maxSink, layers[DEFORM]);
    if (pos.y < minY)
    {
        pos.y = minY;
        velocity.y = std::max(0.f, velocity.y);
    }
    if (dot(velocity, velocity) > .09f)
        brushBranches(pos, 0, radius, length(velocity));
    depth = surface - pos.y + radius;
    float speed = length(flat(velocity));
    Vec top{pos.x, surface, pos.z};
    wake = {};
    if (depth > .003f)
    {
        float impact = touching ? 0 : sat((-velocity.y - .60f) * .25f);
        if (impact > .05f)
        {
            impact *= sat(1.15f * softness());
            burst(top, flat(velocity) * .5f, .59f + impact * .93f, int(1600 * impact), .35f);
            wake.y = impact * 6;
            scatter(top, velocity, impact);
            // A fast vertical entry fractures a ring of crust. Launch the
            // fragments in distinct fans from that contact perimeter, where
            // the volume shader will entrain the remaining powder.
            impactTime = time;
            impactPoint = top;
            impactVelocity = velocity;
            plunge = smooth(3.85f, 8.35f, -velocity.y) * layers[DEFORM] * sat(1.17f * softness());
            if (plunge > .01f)
            {
                for (int sector = 0; sector < 18; ++sector)
                {
                    Vec radial = dir(tau * (sector + rnd() * .9f) / 18);
                    float strength = rnd.range(.33f, 1.14f) * plunge;
                    Vec centre = top + radial * rnd.range(.212f, .293f);
                    Vec fan = radial * rnd.range(1.67f, 4.2f) + flat(velocity) * .49f;
                    fan.y = rnd.range(1.24f, 3.8f) * plunge;
                    burst(centre, fan, strength, int(370 * strength), .078f);
                }
            }
        }
        float loose = 0;
        if (length(pos - prev) > .00008f || !touching || reset || fresh > 0)
            loose = roll(prev, pos, radius);
        if (depth > .012f)
        {
            for (int j : {0, 1, -1, cells, -cells})
                packed[index + j] = std::max(packed[index + j], std::min(.211f + deep() * .055f, depth - .019f));
        }
        float push = sat(speed * .29f) * sat(depth / .112f) * sat(1.2f * softness()) * sqrtf(loose);
        if (push > .01f)
        {
            Vec side = unit(cross(velocity, {0, 1, 0}));
            for (float sign : {-1.f, 1.f})
                burst(top + side * (sign * .224f) + unit(flat(velocity)) * .125f,
                      flat(velocity) * .55f + side * (sign * push * 2.35f), push * 1.05f, int(9500 * dt * push + rnd()),
                      .119f);
            wake = wake + flat(velocity) * sat(depth / .082f);
        }
    }
    if (length(wake) > .04f)
    {
        powderCentre = pos;
        powderTime = 2.95f;
    }
    touching = depth > .003f;
    Vec moved = flat(pos - prev);
    if (length(moved) > .000001f)
    {
        auto axis = XMVectorSet(moved.z, 0, -moved.x, 0);
        auto q = XMQuaternionRotationAxis(axis, length(moved) / radius * (held ? .35f : 1));
        XMStoreFloat4(&spin, XMQuaternionNormalize(XMQuaternionMultiply(XMLoadFloat4(&spin), q)));
    }
}

void Simulation::step(float dt)
{
    time += dt;
    travelled += dt * wind;
    const float previousFresh = fresh;
    fresh = std::max(0.f, fresh - dt * .42f);
    powderTime = std::max(0.f, powderTime - dt);
    for (int i = 0; i < LAYER_COUNT; ++i)
        layers[i] = mix(layers[i], float(enabled[i]), 1 - expf(-8 * dt));
    ground.drifts = layers[DRIFTS];
    float t = 1 - expf(-5.1f * dt);
    light = {mix(light.yaw, target.yaw, t),           mix(light.elevation, target.elevation, t),
             mix(light.exposure, target.exposure, t), mix(light.fog, target.fog, t),
             mix(light.night, target.night, t),       mix(light.overcast, target.overcast, t),
             mix(light.sun, target.sun, t),           mix(light.sky, target.sky, t),
             mix(light.horizon, target.horizon, t),   mix(light.zenith, target.zenith, t)};
    // Depth of arriving powder, in metres. Only the accelerated flurry (F)
    // overrides the weather. Keep a dry, windless trail indefinitely.
    const float snow = .00425f * fall * layers[FLAKES];
    const float transport = .00086f * wind * layers[STREAM];
    const float fill = dt * (.41f * (previousFresh + fresh) + layers[REFILL] * layers[DEFORM] * (snow + transport));
    bury += fill;
    if (fill > 0)
    {
        for (auto& d : packed)
            d = std::max(0.f, d - .76f * fill);
        for (auto& d : compressed)
            d = std::max(0.f, d - (.79f + .28f * sat(d * 3.5f)) * fill);
        // Ground drift does not reload the branches. Only falling snow
        // and the accelerated flurry put a new coat on exposed needles.
        float coat = dt * (.41f * (previousFresh + fresh) + layers[REFILL] * layers[DEFORM] * snow) * 1.24f;
        for (size_t i = 0; i < ground.trees.size(); ++i)
        {
            Tree& tree = ground.trees[i];
            if (tree.load >= 1 || coat <= 0)
                continue;
            const auto& crown = canopy.crowns[i];
            tree.load = std::min(1.f, tree.load + coat);
            for (size_t j = crown.first; j < crown.end; ++j)
                canopy.limbs[j].load = std::min(1.f, canopy.limbs[j].load + coat);
        }
    }
    // Substep the vertical spring and stamp swept segments even at low frame rates.
    int n = std::max(1, int(ceilf(dt * 120)));
    Vec strongest{};
    for (int i = 0; i < n; ++i)
    {
        ballStep(dt / n);
        if (dot(wake, wake) > dot(strongest, strongest))
            strongest = wake;
    }
    wake = strongest;
    landingCount = 0;
    for (size_t i = 0; i < particles.size();)
    {
        Particle& a = particles[i];
        a.age += dt;
        if (a.age < 0)
        {
            ++i;
            continue;
        }
        bool dust = a.type == 2, branch = a.source != PARTICLE_GROUND;
        float drag = dust ? (branch ? 1.29f : 2.45f) : (a.type == 0 ? 1.38f : .88f);
        const Vec previous = a.pos;
        // Use the same wind direction as the Eulerian volume and flakes.
        Vec windForce = Vec(.93f, 0, -.37f) * (wind * (dust ? .50f : .16f));
        if (branch)
        {
            // Release can occur part way through a frame. Integrate
            // linear drag and gravity only over the airborne interval.
            float elapsed = std::min(dt, a.age);
            Vec terminal = (windForce - Vec(0, dust ? 6.7f : 9.81f, 0)) / drag;
            float loss = -std::expm1(-drag * elapsed);
            a.pos = a.pos + terminal * elapsed + (a.velocity - terminal) * (loss / drag);
            a.velocity = mix(a.velocity, terminal, loss);
        }
        else
        {
            a.velocity = a.velocity * expf(-drag * dt);
            a.velocity.y -= dt * (dust ? .99f : 9.81f);
            a.velocity = a.velocity + windForce * dt;
            a.pos = a.pos + a.velocity * dt;
        }
        float below = ground.height(a.pos) - a.pos.y;
        // A clump returns to the snow once, at the intersection of its
        // trajectory and the bank. Interpolate the crossing so fast clumps
        // from the treetops don't skip over the crest at low frame rates.
        if (a.type == 1 && a.size >= .006f && below >= -.43f * a.size && a.velocity.y < -.35f && a.age < a.life)
        {
            float start = previous.y - ground.height(previous) - .43f * a.size;
            Vec contact = mix(previous, a.pos, sat(start / std::max(.00001f, start + below + .43f * a.size)));
            if (!nativeOnly && landingCount < LANDING_CAPACITY && layers[DEFORM] > .01f
                && std::max(std::abs(contact.x), std::abs(contact.z)) < FIELD_SIZE * .5f)
            {
                fallout.landings[landingCount++] = {contact.x, contact.z, a.size, -a.velocity.y};
            }
            if (branch && a.size > .031f && a.seed > .36f)
            {
                // A heavy clump breaks up, sending a small puff along the
                // ground. Recycle the same particle without another burst.
                a.pos = contact;
                float lift = .28f + .065f * std::min(-a.velocity.y, 7.f) + .21f * a.seed;
                a.velocity = flat(a.velocity) * .28f + dir(tau * a.seed) * .34f;
                a.velocity.y = lift;
                a.type = 2;
                a.age = 0;
                a.life = .24f + .29f * a.seed;
                a.size *= 2.45f;
                ++i;
                continue;
            }
            particles[i] = particles.back();
            particles.pop_back();
            continue;
        }
        if (dust && below > -.045f && a.velocity.y < 0)
        {
            a.pos.y += below + .045f;
            a.velocity.y *= -.23f;
        }
        if (a.age > a.life || (!dust && below > .012f && a.velocity.y < 0))
        {
            particles[i] = particles.back();
            particles.pop_back();
        }
        else
            ++i;
    }
}
} // namespace snow
