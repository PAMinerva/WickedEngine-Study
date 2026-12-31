#include "Snow.h"

namespace snow
{
using namespace wi::graphics;

// Emit only where a new contact breaks the surface. The actual flight,
// impact, burial and second contact are resolved on the GPU, against the
// displaced surface instead of the intact height map used for broad phase.
void Simulation::crumble(Vec p, Vec impulse, float r, int state)
{
    if (nativeOnly || fragments.size() >= CLOD_CAPACITY || r < .0034f)
        return;
    float seed = crust();
    // On a sheared edge store the direction into the cut until the GPU
    // can find the break line on the displaced surface.
    float embed = state == CLOD_SHOULDER ? crust.range(.09f, .46f)
                : state == CLOD_LIP      ? crust.range(-.238f, .048f)
                                         : crust.range(-.48f, -.06f);
    const size_t primary = fragments.size();
    const bool shoulder = state == CLOD_SHOULDER;
    fragments.push_back({p, r, impulse, seed, crust() * tau, 0, embed, float(state), {}, {}});
    if (shoulder)
        fragments.back().bond = {0, r, seed, 0};
    if ((state != CLOD_LIP && state != CLOD_SHOULDER) || r < (shoulder ? .029f : .034f) || deep() < .3f)
        return;

    // A thick slab sometimes splits along the lip. Give the small lobes
    // part of its volume, leaving the timing and supply of the next break
    // independent of the number of pieces in this one.
    Random crack{crust.state ^ 0x7d1b3a5du};
    Vec tangent = cross({0, 1, 0}, impulse);
    float side = crack() < .5f ? -1.f : 1.f;
    float retained = 1;
    int chips = int(state == CLOD_SHOULDER ? crack.range(.85f, 2.86f) : crack.range(.70f, 2.93f));
    for (int j = 0; j < chips && fragments.size() < CLOD_CAPACITY; ++j)
    {
        float fraction = j ? crack.range(.38f, .52f) : crack.range(.49f, .69f);
        // A rolling ball chips the lip immediately. Buried legs first load
        // one coherent slab. All its lobes must locate exactly the same
        // hinge on the GPU, even if a slot is reused on the next step.
        float offset = (j ? -side : side) * r * (shoulder ? crack.range(.69f, 1.01f) : crack.range(.68f, 1.53f));
        Vec centre = shoulder ? p : p + tangent * offset;
        float attachment = shoulder ? embed + crack.range(-.19f, -.017f) : crack.range(-.19f, .02f);
        fragments.push_back({centre, r * fraction, impulse, crack(), crack() * tau, 0, attachment, float(state), {}, {}});
        if (shoulder)
        {
            // Give the two sides of the break complementary faces. Their
            // distances add up to the original centre-to-centre spacing.
            auto& tip = fragments.back();
            tip.bond = {offset, r, seed, 0};
            float span = std::abs(offset);
            float face = span / (1 + fraction);
            (offset > 0 ? fragments[primary].seam.w : fragments[primary].seam.z) = face;
            (offset > 0 ? tip.seam.z : tip.seam.w) = span - face;
        }
        retained -= fraction * fraction * fraction;
    }
    fragments[primary].radius *= std::cbrt(retained);
}

// A planted boot turning into the bank can break a few crumbs even
// after the body stops. Sample its actual travel, independently of the
// stride RNG. The GPU rejects candidates with no failing support.
void Simulation::scuff(Vec a, Vec b, int leg)
{
    float travel = length(flat(b - a));
    if (nativeOnly || layers[POWDER] < .01f || travel < .00004f || travel > .87f || ground.height(b) - b.y < .06f)
        return;
    Vec axis = flat(b - a) / travel;
    Vec side = cross({0, 1, 0}, axis);
    float& next = nextScuff[leg];
    while (next <= travel && fragments.size() < CLOD_CAPACITY)
    {
        Vec at = mix(a, b, next / travel);
        next += grit.range(.011f, .026f);
        float angle = grit.range(-1.04f, 1.04f);
        Vec normal = axis * cosf(angle) + side * sinf(angle);
        float radius = grit.range(.014f, .030f);
        Vec inward = normal * -1.f;
        inward.y = 1; // require an active collapse within reach of this boot
        fragments.push_back({at + normal * .112f, radius, inward, grit(), grit() * tau, 0, 0, float(CLOD_RAVEL), {}, {}});
    }
    next = std::max(0.f, next - travel);
}

void Simulation::bootDebris(Vec at, float yaw, float strength, float depth, bool left)
{
    if (nativeOnly || depth < .018f)
        return;
    Vec forward = dir(yaw), right = dir(yaw + pi * .5f);
    float deep = smooth(.11f, .38f, depth);
    float scale = (.71f + .24f * strength + .21f * deep) * smooth(.012f, .083f, depth);
    // Clusters, not a row of equally spaced beads. A toe chips the forward
    // lip and pushes a few larger pieces mostly to the outside of a step.
    // A submerged boot is already moving inside the trail cut by the
    // shins. Its main release comes when it lifts out of the powder.
    int n = int(crust.range(.73f, 4.65f) * (1 - .45f * deep));
    for (int j = 0; j < n; ++j)
    {
        float side = (crust() < .72f ? 1.f : -1.f) * (left ? -1.f : 1.f);
        float a = j == 0 ? crust.range(-.56f, .56f) : side * crust.range(.65f, 2.81f);
        Vec radial = right * sinf(a) + forward * cosf(a);
        float reach = .084f + .047f * deep;
        Vec rim = at + radial * reach + forward * (.112f * cosf(a) + .014f);
        float size = scale * crust.range(.014f, .031f);
        int pieces = int(crust.range(1, 3.64f));
        for (int i = 0; i < pieces; ++i)
        {
            float radius = size * (i == 0 ? 1 : crust.range(.26f, .81f));
            Vec p = rim + dir(tau * crust()) * (size * crust.range(.12f, 1.65f));
            bool launch = i && crust() < .51f;
            Vec v = (radial * crust.range(.28f, 1.24f) + forward * crust.range(-.23f, .68f)) * strength;
            v.y = crust.range(.41f, 1.68f) * strength;
            p.y += .017f;
            crumble(p, v, radius, launch ? CLOD_EJECTED : CLOD_BANK);
        }
    }
}

void Simulation::rollDebris(Vec a, Vec b, float r, float depth)
{
    if (nativeOnly || r < .08f || depth < .011f || layers[POWDER] < .01f)
        return;
    Vec ab = flat(b - a);
    float distance = length(ab);
    if (distance < .00004f)
        return;
    Vec heading = ab / distance, side = cross({0, 1, 0}, heading);
    float mouth = sqrtf(std::max(.0f, sq(r) - sq(std::max(0.f, r - depth))));
    float force = sat(length(flat(velocity)) * .31f);
    // Measure arc length rather than spawning once per frame. A drag
    // can span several cohorts, a slow roll can go frames without one.
    while (nextSlice <= distance)
    {
        float sign = crust() < .5f ? 1.f : -1.f;
        Vec out = side * sign;
        Vec p = mix(a, b, nextSlice / distance);
        nextSlice += crust.range(.074f, .243f) * (.86f + .14f * r / radius);
        float strength = sat(depth / .132f) * (.78f + .43f * force) * sat(1.25f * softness());
        float size = crust.range(.018f, .041f) * strength;
        Vec lip = p + out * (mouth + crust.range(-.026f, .047f));
        lip.y = ground.height(lip) + .053f;
        int n = int(crust.range(1.f, 3.85f));
        for (int i = 0; i < n; ++i)
        {
            Vec offset = (heading * crust.range(-1.08f, 1.26f) + out * crust.range(-.73f, .71f)) * size;
            Vec v = (out * crust.range(.3f, 1.71f) + heading * crust.range(-.46f, 1.33f)) * force;
            v.y = crust.range(.48f, 1.64f) * strength;
            if (!i && size > .021f && crust() < .62f)
                crumble(lip + offset - heading * .094f, out * -1.f, size, CLOD_LIP);
            else
                crumble(lip + offset, v, size * (i ? crust.range(.3f, .81f) : 1.f),
                        i && crust() < .38f ? CLOD_EJECTED : CLOD_BANK);
        }
    }
    nextSlice -= distance;
}

void Simulation::scatter(Vec top, Vec speed, float strength)
{
    if (nativeOnly || layers[DEFORM] < .01f || layers[POWDER] < .01f)
        return;
    float plunge = smooth(3.4f, 8.5f, -speed.y);
    int sectors = int((7 + 7 * plunge) * strength);
    for (int i = 0; i < sectors; ++i)
    {
        Vec outward = dir((i + crust()) * tau / sectors);
        Vec p = top + outward * crust.range(.21f, .31f);
        Vec fan = outward * crust.range(.72f, 2.52f) + flat(speed) * .32f;
        fan.y = crust.range(.62f, 2.f) + plunge * crust.range(.03f, 2.24f);
        float size = crust.range(.010f, .027f) + plunge * .009f;
        int count = int(crust.range(2, 5));
        for (int j = 0; j < count; ++j)
        {
            Vec q = p + dir(tau * crust()) * crust.range(.008f, .061f);
            q.y = ground.height(q) + .024f;
            Vec v = fan * crust.range(.44f, 1.02f) + dir(tau * crust()) * crust.range(.065f, .53f);
            crumble(q, v * strength, size * crust.range(.29f, 1.f), CLOD_EJECTED);
        }
    }
}

// Twenty chipped, lumpy shapes share one subdivided icosahedron topology.
// Shared vertices give the pieces continuous edges and smoothly bent normals
// even when the close-up camera is only a few centimetres away.
static Mesh templates()
{
    Mesh mesh;
    const float t = (1.f + sqrtf(5.f)) * .5f;
    std::vector<Vec> nodes = {{-1, t, 0},  {1, t, 0},  {-1, -t, 0}, {1, -t, 0}, {0, -1, t},  {0, 1, t},
                              {0, -1, -t}, {0, 1, -t}, {t, 0, -1},  {t, 0, 1},  {-t, 0, -1}, {-t, 0, 1}};
    const uint32_t faces[][3] = {{0, 11, 5},  {0, 5, 1},  {0, 1, 7},  {0, 7, 10}, {0, 10, 11}, {1, 5, 9}, {5, 11, 4},
                                 {11, 10, 2}, {10, 7, 6}, {7, 1, 8},  {3, 9, 4},  {3, 4, 2},   {3, 2, 6}, {3, 6, 8},
                                 {3, 8, 9},   {4, 9, 5},  {2, 4, 11}, {6, 2, 10}, {8, 6, 7},   {9, 8, 1}};
    for (auto& v : nodes)
        v = unit(v);
    for (auto& f : faces)
        mesh.indices.insert(mesh.indices.end(), {f[0], f[1], f[2]});
    for (int level = 0; level < 3; ++level)
    {
        const size_t count = nodes.size();
        std::vector<uint32_t> mid(count * count, 0);
        auto midpoint = [&](uint32_t a, uint32_t b) {
            if (!mid[a * count + b])
            {
                mid[a * count + b] = mid[b * count + a] = uint32_t(nodes.size());
                nodes.push_back(unit(nodes[a] + nodes[b]));
            }
            return mid[a * count + b];
        };
        std::vector<uint32_t> previous;
        previous.swap(mesh.indices);
        for (size_t j = 0; j < previous.size(); j += 3)
        {
            uint32_t a = previous[j], b = previous[j + 1], c = previous[j + 2];
            auto d = midpoint(a, b), e = midpoint(b, c), f = midpoint(c, a);
            mesh.indices.insert(mesh.indices.end(), {a, d, f, d, b, e, f, e, c, d, e, f});
        }
        // Both index lists address the same vertices. Reserve the finest
        // silhouette for the macro shot, where a chip spans 100+ pixels.
        if (level == 2)
        {
            assert(previous.size() == CLOD_COARSE_INDICES);
            mesh.indices.insert(mesh.indices.end(), previous.begin(), previous.end());
        }
    }
    assert(nodes.size() == CLOD_VERTICES);
    Random rng{7151};
    for (int k = 0; k < CLOD_SHAPES; ++k)
    {
        std::vector<Vec> shape(nodes), normals(nodes.size());
        Vec scale = {rng.range(.76f, 1.49f), rng.range(.63f, 1.09f), rng.range(.65f, 1.23f)};
        Vec cut = unit(dir(rng() * tau) + Vec(0, rng.range(-1, 1), 0));
        Vec lobe = unit(dir(rng() * tau) + Vec(0, rng.range(-1, 1), 0));
        float plane = rng.range(.61f, .93f);
        float roughness = rng.range(.069f, .127f);
        for (auto& p : shape)
        {
            float h = dot(p, lobe);
            // Connected scales of fracture and a small broken facet. Avoid
            // silhouette spikes from independent per-vertex perturbations.
            float ripple = sinf(6.7f * p.x + k * 1.7f + 2.f * p.z) * cosf(4.5f * p.y - p.z * 5 + k);
            ripple += .38f * sinf(13.2f * p.z + k) * sinf(10.3f * p.x - p.y * 8.f);
            p = p * (.931f + .235f * h * h + roughness * ripple + rng.range(-.025f, .025f));
            float facet = dot(p, cut) - plane;
            p = p - cut * .475f * (facet + sqrtf(facet * facet + .009f));
            p = {p.x * scale.x, p.y * scale.y, p.z * scale.z};
        }
        for (size_t j = 0; j < mesh.indices.size() - CLOD_COARSE_INDICES; j += 3)
        {
            const auto* v = mesh.indices.data() + j;
            Vec n = cross(shape[v[1]] - shape[v[0]], shape[v[2]] - shape[v[0]]);
            for (int l = 0; l < 3; ++l)
                normals[v[l]] = normals[v[l]] + n;
        }
        for (size_t j = 0; j < shape.size(); ++j)
            mesh.vertex(shape[j], unit(normals[j]), 1, 1);
    }
    return mesh;
}

void Renderer::initFragments()
{
    GPUBufferDesc desc;
    desc.size = CLOD_CAPACITY * sizeof(SnowClod);
    desc.stride = sizeof(SnowClod);
    desc.bind_flags = BindFlag::SHADER_RESOURCE | BindFlag::UNORDERED_ACCESS;
    desc.misc_flags = ResourceMiscFlag::BUFFER_STRUCTURED;
    if (!GetDevice()->CreateBuffer(&desc, nullptr, &chunks))
        wilog_error("Snow fragment buffer allocation failed");
    GetDevice()->SetName(&chunks, "Snow / fractured crust");
    lumps.upload(templates());
}

void Renderer::drawFragments(CommandList cmd, bool shadowPass) const
{
    auto* d = GetDevice();
    (shadowPass ? fragmentShadows : fragmentDraw).bind(cmd);
    d->BindResource(&lumps.vertices, 7, cmd);
    d->BindResource(&chunks, 8, cmd);
    d->BindIndexBuffer(&lumps.indices, IndexBufferFormat::UINT32, 0, cmd);
    uint32_t full = lumps.count - CLOD_COARSE_INDICES;
    if (frame.stampInfo.y > 0 && !shadowPass)
        d->DrawIndexedInstanced(full, fragmentCount, 0, 0, 0, cmd);
    else
        d->DrawIndexedInstanced(CLOD_COARSE_INDICES, fragmentCount, full, 0, 0, cmd);
}

void Renderer::moveFragments(CommandList cmd, const Simulation& sim) const
{
    auto* d = GetDevice();
    d->EventBegin("Snow / clods", cmd);
    ResourceState before = ResourceState::SHADER_RESOURCE;
    if (!sim.fragments.empty())
    {
        uint32_t first = uint32_t(frame.fragments.y);
        uint32_t count = uint32_t(sim.fragments.size());
        uint32_t straight = std::min(uint32_t(CLOD_CAPACITY) - first, count);
        d->Barrier(GPUBarrier::Buffer(&chunks, before, ResourceState::COPY_DST), cmd);
        d->UpdateBuffer(&chunks, sim.fragments.data(), cmd, straight * sizeof(SnowClod), first * sizeof(SnowClod));
        if (count > straight)
            d->UpdateBuffer(&chunks, sim.fragments.data() + straight, cmd, (count - straight) * sizeof(SnowClod));
        before = ResourceState::COPY_DST;
    }
    d->Barrier(GPUBarrier::Buffer(&chunks, before, ResourceState::UNORDERED_ACCESS), cmd);
    d->BindComputeShader(&simulateFragments, cmd);
    d->BindDynamicConstantBuffer(sim.strokes, 4, cmd);
    d->BindResource(&yielding, 7, cmd);
    d->BindUAV(&chunks, 0, cmd);
    d->Dispatch((fragmentCount + 63) / 64, 1, 1, cmd);
    d->Barrier(GPUBarrier::Buffer(&chunks, ResourceState::UNORDERED_ACCESS, ResourceState::SHADER_RESOURCE), cmd);
    auto rp = RenderPassImage::DepthStencil(&fragmentDepth, RenderPassImage::LoadOp::CLEAR,
                                            RenderPassImage::StoreOp::STORE, fragmentDepth.desc.layout,
                                            ResourceState::DEPTHSTENCIL, fragmentDepth.desc.layout);
    d->RenderPassBegin(&rp, 1, cmd);
    Viewport view;
    view.width = float(fragmentDepth.desc.width);
    view.height = float(fragmentDepth.desc.height);
    d->BindViewports(1, &view, cmd);
    Rect area{0, 0, int(view.width), int(view.height)};
    d->BindScissorRects(1, &area, cmd);
    // The shadow and colour passes seat each piece on the same loose
    // surface. Particle motion and subsequent collisions use the bed.
    d->BindResource(&mem[1], 2, cmd);
    drawFragments(cmd, true);
    d->RenderPassEnd(cmd);
    d->BindResource(&mem[0], 2, cmd);
    d->EventEnd(cmd);
}
} // namespace snow
