#include "Landscape.h"
#include "../../Editor/ModelImporter.h"

namespace snow
{
uint32_t Mesh::vertex(Vec p, Vec normal, float material, float occlusion, XMFLOAT4 attr)
{
    vertices.push_back({pack(p, material), pack(normal, occlusion), attr});
    return uint32_t(vertices.size() - 1);
}

void Mesh::quad(uint32_t a, uint32_t b, uint32_t c, uint32_t d)
{
    indices.insert(indices.end(), {a, b, c, a, c, d});
}

void Mesh::cylinder(Vec a, Vec b, float r0, float r1, int sides, float material, float ao)
{
    uint32_t first = uint32_t(vertices.size());
    Vec axis = unit(b - a);
    Vec right = unit(cross(axis, std::abs(axis.y) > .9f ? Vec(1, 0, 0) : Vec(0, 1, 0)));
    Vec up = cross(right, axis);
    for (int k = 0; k <= sides; ++k)
    {
        float th = tau * k / sides;
        Vec n = right * cosf(th) + up * sinf(th);
        vertex(a + n * r0, n, material, ao);
        vertex(b + n * r1, n, material, ao);
        uint32_t j = first + k * 2;
        if (k)
            quad(j - 2, j - 1, j + 1, j);
    }
}

static void makeBall(Mesh& m)
{
    wi::scene::Scene asset;
    ImportModel_GLTF(SNOW_ASSETS "Ball.glb", asset);
    if (!asset.meshes.GetCount())
        return;
    auto& sphere = asset.meshes[0];
    for (auto p : sphere.vertex_positions)
    {
        Vec n = unit(p);
        m.vertex(p, n, 1, 1);
    }
    m.indices.assign(sphere.indices.begin(), sphere.indices.end());
}

// Needles grow on two sides of a drooping rachis. The snow above each twig
// is a separate, rounded, tapered volume. Keep its axis and the offset apart
// so a whole branch can spring up and shed its load without scaling the tree.
static void bough(Mesh& m, Random& rnd, Canopy::Shape& shape)
{
    size_t index = 0;
    float bend = rnd.range(.24f, .52f);
    float curl = rnd.range(-.17f, .095f);
    float sweep = rnd.range(-.17f, .17f);
    float bendSide = rnd.range(.88f, 1.67f);
    auto sag = [=](Vec p) {
        p.y = .106f * p.x - bend * p.x * p.x - bendSide * p.z * p.z - .13f * std::abs(p.z)
              + curl * sq(smooth(.54f, 1.f, p.x));
        p.z += sweep * p.x * p.x;
        return p;
    };
    auto twig = [&](Vec start, Vec end, bool main) {
        Vec tangent = unit(end - start);
        Vec across = cross(tangent, {0, 1, 0});
        float w = main ? rnd.range(.047f, .084f) : rnd.range(.036f, .082f);
        float covering = rnd() < (main ? .0f : .19f) ? 0 : rnd.range(.63f, 1.28f);
        int pieces = main ? 15 : 7, sides = main ? 8 : 6;
        auto& branch = shape[index++];
        if (covering > 0)
        {
            float length = rnd.range(.71f, 1.03f);
            branch.width = w * covering;
            branch.snow = sag(mix(start, end, length * .82f));
            float phase = tau * rnd();
            float sagTip = rnd.range(.01f, .077f);
            for (int j = 0; j <= pieces; ++j)
            {
                float t = float(j) / pieces;
                float pocket = .92f + .17f * cosf(13 * t + phase) + .117f * sinf(21 * t + phase * 2);
                float r = w * (1 - .27f * t) * rnd.range(.82f, 1.17f) * covering * pocket;
                float rounding = sqrtf(smooth(-.075f, .22f, t) * sat((1 - t) * 5.82f));
                Vec axis = sag(mix(start, end, t * length) + across * (.009f * sinf(t * 17 + phase)));
                float u = t * length;
                Vec along = unit(sag(mix(start, end, u + .01f)) - sag(mix(start, end, u - .01f)));
                Vec top = unit(cross(across, along));
                Vec side = cross(along, top);
                float hang = sagTip * smooth(.70f, 1, t);
                for (int k = 0; k <= sides; ++k)
                {
                    float angle = tau * k / sides;
                    Vec n = top * cosf(angle) + side * sinf(angle);
                    float pillow =
                        1 + .14f * sinf(3 * angle + phase + t * 10) + .11f * sinf(2 * angle - phase + t * 19);
                    Vec offset = n * (r * rounding * pillow);
                    offset.y *= offset.y > 0 ? 1.07f : .56f;
                    offset.y += .038f * (1 - .53f * t) - hang + .012f * sinf(13 * t + phase);
                    Vec normal = unit(n + along * (.23f * sinf(13 * t + phase) + 1.85f * smooth(.8f, 1.f, t)));
                    uint32_t v = m.vertex(axis, normal, 1, .48f + .45f * t, pack(offset, rnd()));
                    if (k && j)
                        m.quad(v - sides - 2, v - sides - 1, v, v - 1);
                }
            }
        }
        // A curved woody axis retains its own shape as the load slides off.
        Vec joint = sag(mix(start, end, .56f));
        branch.start = sag(start);
        branch.middle = joint;
        branch.end = sag(end);
        m.cylinder(sag(start), joint, main ? .015f : .006f, main ? .009f : .004f, 4, 0, .62f);
        m.cylinder(joint, sag(end), main ? .009f : .004f, .0016f, 3, 0, .68f);
        int pairs = main ? 12 : 8;
        float curtain = rnd.range(.59f, 1.12f);
        for (int i = 0; i < pairs; ++i)
            for (float sign : {-1.f, 1.f})
            {
                float t = (i + rnd() * .8f) / pairs;
                Vec a = sag(mix(start, end, t));
                float size = rnd.range(.091f, .246f) * (1 - .32f * t) * curtain;
                Vec way = unit(tangent * rnd.range(.3f, .92f) + across * (sign * rnd.range(.18f, .65f))
                               + Vec(0, rnd.range(-1.43f, .28f), 0));
                Vec normal = unit(cross(way, Vec(0, 0, 1)) + Vec(0, .35f, 0));
                Vec edge = unit(cross(way, {rnd.range(-1, 1), rnd.range(-1, 1), rnd.range(-1, 1)})) * size
                           * rnd.range(.16f, .32f);
                Vec b = a + way * size;
                float seed = rnd();
                float ao = rnd.range(.54f, .91f);
                auto add = [&](Vec p, float u, float v) { return m.vertex(p, normal, 2, ao, {u, v, seed, 0}); };
                uint32_t k = add(a - edge, -1, 0);
                add(a + edge, 1, 0);
                add(b + edge, 1, 1);
                add(b - edge, -1, 1);
                m.quad(k, k + 1, k + 2, k + 3);
            }
    };
    twig({0, 0, 0}, {1, 0, 0}, true);
    for (int j = 0; j < 7; ++j)
        for (float side : {-1.f, 1.f})
        {
            float x = .058f + (j + rnd() * .98f) * .121f;
            float len = (.56f - .455f * x) * rnd.range(.62f, 1.26f);
            float a = rnd.range(.52f, 1.27f);
            twig({x, 0, 0}, {x + len * cosf(a), 0, side * len * sinf(a)}, false);
        }
}

static void spruces(Landscape& world, const Ground& ground, Canopy& canopy)
{
    canopy = {};
    Random templates{1137};
    for (int i = 0; i < Landscape::kinds; ++i)
        bough(world.boughs[i], templates, canopy.forms[i]);
    int id = 0;
    for (auto& t : ground.trees)
    {
        auto& crown = canopy.crowns[id];
        crown.first = canopy.limbs.size();
        Random rnd{7819 + uint32_t(id) * 7192};
        float bottom = ground.height(t.x, t.z) - .32f;
        Vec trunk{t.x, bottom, t.z};
        Vec lean = dir(tau * rnd()) * rnd.range(.11f, .41f);
        Vec tip = dir(tau * rnd()) * rnd.range(.05f, .32f);
        auto stem = [&](float s) {
            return trunk + Vec(0, t.height * s, 0) + lean * sq(s) + tip * sq(smooth(.81f, 1.f, s));
        };
        // Most leaders bend at the top. Each whorl begins on that same curve.
        for (int i = 0; i < 16; ++i)
        {
            float s = i / 16.f;
            float r0 = .014f * t.height + .027f;
            world.trunks.cylinder(stem(s), stem(s + .0625f), mix(r0, .008f, s), mix(r0, .008f, s + .0625f), 11, 0);
        }
        float exposure = tau * rnd(), gap = tau * rnd();
        float silhouette = rnd.range(.53f, .91f);
        float dipOfTree = rnd.range(.05f, .31f);
        float canopyLoad = rnd.range(.68f, 1.21f);
        float taper = rnd.range(.09f, .23f);
        float phase = rnd() * tau;
        for (float h = t.height * .083f; h < t.height * 1.003f;)
        {
            float s = h / t.height, interval = (.398f - .211f * s) * rnd.range(.54f, 1.32f);
            int steps = int(8.7f - 4.1f * s + rnd.range(-1, 1));
            float begin = rnd() * tau;
            float whorl = .92f + .131f * sinf(21 * s + phase) + .084f * sinf(s * 47 + phase);
            for (int j = 0; j < steps; ++j)
            {
                if (rnd() < .086f)
                    continue;
                float angle = begin + tau * (j + rnd.range(-.46f, .46f)) / steps;
                float full =
                    1 + .23f * cosf(angle - exposure) - .47f * sq(sq(std::max(0.f, cosf(angle - gap + s * 9))));
                float length = t.reach * powf(std::max(.0f, 1 - s), silhouette);
                float span = (length + .19f) * rnd.range(.71f, 1.28f) * full * whorl;
                float dip = dipOfTree + .364f * (1 - s) - .47f * smooth(.93f, 1.f, s) + rnd.range(-.21f, .31f);
                span *= .68f + .32f * smooth(.02f, taper, s);
                float heavy = rnd() < .14f ? rnd.range(.041f, .32f) : rnd.range(.65f, 1.36f) * canopyLoad;
                if (h - (sinf(dip) + .3f) * span < .03f)
                    heavy *= .28f;
                int kind = int(rnd() * Landscape::kinds);
                auto& mesh = world.boughs[kind];
                Vec root = stem(s + rnd.range(-.48f, .48f) * interval / t.height);
                float sky = .52f + .42f * s + .15f * cosf(angle - exposure);
                float delay = rnd() * .34f + (root.y - bottom) / t.height * .59f;
                float index = float(canopy.limbs.size());
                canopy.limbs.push_back({root, angle, span, dip, heavy, delay, kind});
                crown.reach = std::max(crown.reach, snow::length(flat(root - trunk)) + span * 1.38f);
                mesh.instances.push_back({pack(root, angle), {span, dip, heavy, float(id)}, {index, sky, 0, 0}});
            }
            h += interval;
        }
        crown.end = canopy.limbs.size();
        ++id;
    }
}

// The outer forest uses two instanced glTF meshes. Keep the snow and needles
// distinct, so the cover controls and time of day affect every distance.
static void outerSpruce(Mesh& m, const char* file)
{
    wi::scene::Scene asset;
    ImportModel_GLTF(file, asset);
    for (size_t i = 0; i < asset.meshes.GetCount(); ++i)
    {
        auto& mesh = asset.meshes[i];
        auto* name = asset.names.GetComponent(asset.meshes.GetEntity(i));
        if (!name || mesh.vertex_normals.size() != mesh.vertex_positions.size())
            continue;
        bool leaves = name->name.find("needles") == 0;
        bool snow = name->name.find("snow") == 0;
        float material = leaves ? 5.f : (snow ? 6.f : 7.f);
        auto start = uint32_t(m.vertices.size());
        for (size_t j = 0; j < mesh.vertex_positions.size(); ++j)
        {
            Vec p = mesh.vertex_positions[j] / 10.1f;
            // Keep the leader narrow in silhouette even when several small
            // snow patches are merged into one triangle in the distance.
            float taper = 1 - .57f * smooth(.79f, 1.f, p.y);
            p.x *= taper;
            p.z *= taper;
            p.y -= .107f * length(flat(p));
            XMFLOAT2 uv = mesh.vertex_uvset_0.empty() ? XMFLOAT2{} : mesh.vertex_uvset_0[j];
            float exposure = sat(length(flat(p)) / (.045f + .137f * (1 - p.y)));
            m.vertex(p, mesh.vertex_normals[j], material, (.34f + .66f * exposure) * (.7f + .3f * p.y),
                     {uv.x, uv.y, 0, -1});
        }
        for (auto index : mesh.indices)
            m.indices.push_back(index + start);
    }
}

static void distant(Mesh& closer, Mesh& farTrees, const Ground& g)
{
    outerSpruce(closer, SNOW_ASSETS "Spruce.glb");
    outerSpruce(farTrees, SNOW_ASSETS "SpruceFar.glb");
    // Young trees flank the opening without masking the solar disc. They
    // sit beyond the interactive snowfield and pick up the outer shadow map.
    Random valley{10431};
    Vec along = dir(-.859f), across = dir(-.859f + pi * .5f);
    for (int i = 0; i < 62; i++)
    {
        float r = valley.range(15.7f, 38.2f);
        float side = (i % 2 ? -1.f : 1.f);
        float offset = side * valley.range(r > 22.f ? 1.12f : 2.61f, 8.35f) - 1.12f;
        Vec p = along * r + across * offset;
        p.y = g.height(p) - .38f;
        float size = valley.range(3.21f, 7.24f);
        if (std::abs(offset + 1.12f) < 1.9f)
            size = std::min(size, .056f * r - p.y + .25f);
        if (size < 1.53f)
            continue;
        auto& mesh = r < 27 ? closer : farTrees;
        mesh.instances.push_back({pack(p, valley() * tau),
                                  {size, valley.range(.75f, 1.15f), valley.range(.61f, 1.03f), 0},
                                  {valley.range(-.051f, .051f), valley.range(-.059f, .059f), valley(), 0}});
    }
    // Silhouettes at three depths give the pass scale in backlight. Stay
    // below the direct sightline to the sun, even from the low camera.
    for (int i = 0; i < 29; ++i)
    {
        float r = valley.range(20.8f, 24.9f) + 6.f * (i % 3);
        float offset = valley.range(-3.8f, 3.9f);
        Vec p = along * r + across * offset;
        p.y = g.height(p) - .16f;
        float top = valley.range(-.43f, 2.23f) + .29f * std::abs(offset);
        float size = std::clamp(top - p.y, 1.24f, 8.44f);
        auto& mesh = r < 27.f ? closer : farTrees;
        mesh.instances.push_back({pack(p, valley() * tau),
                                  {size, valley.range(.61f, .91f), valley.range(.48f, .84f), 0},
                                  {-.018f, .0f, valley(), 0}});
    }
    Random rnd{371};
    for (int i = 0; i < 955; ++i)
    {
        float angle = rnd() * tau, r = sqrtf(rnd.range(260, 3800));
        Vec p = dir(angle) * r;
        float size = rnd.range(3.1f, 10.7f);
        float opening = dot(dir(angle), dir(-.873f));
        if (opening > .81f && r < 36.f)
            continue;
        if (opening > .91f)
            size *= .58f;
        if (std::abs(p.x) < 13 && p.z > 0 && r < 34)
            continue;
        if (std::abs(p.x) < 10 && p.z > 0)
            size *= .45f;
        p.y = g.height(p) - .42f;
        auto& mesh = r < 29.f ? closer : farTrees;
        mesh.instances.push_back({pack(p, rnd() * tau),
                                  {size, rnd.range(.65f, 1.08f), rnd.range(.52f, 1.17f), 0},
                                  {rnd.range(-.055f, .055f), rnd.range(-.055f, .055f), rnd(), 0}});
    }
}

// Polar heightfield with overlapping ridge lines. Integer azimuth frequencies
// keep the join behind the valley seamless even on a full orbit.
static void mountainRange(Mesh& m)
{
    constexpr int segments = 3584, rows = 134;
    m.vertices.reserve((segments + 1) * (rows + 1));
    m.indices.reserve(segments * rows * 6);
    auto ridges = [](float a, float r) {
        float h = 0, f = 5, magnitude = 1;
        for (int i = 0; i < 8; ++i)
        {
            float line =
                sinf(roundf(f) * a + 3.1f + .034f * r) * .64f + sinf(roundf(f * 1.79f) * a + 2.67f - r * .027f) * .36f;
            h += magnitude * (.52f - std::abs(line));
            magnitude *= .515f;
            f *= 2.02f;
            r *= 1.83f;
        }
        return h;
    };
    for (int j = 0; j <= rows; ++j)
        for (int i = 0; i <= segments; ++i)
        {
            float theta = tau * (float(i) / segments - .5f);
            float r = 56 + j * 2.88f;
            float open = smooth(.56f, 1, dot(dir(theta), dir(-.873f)));
            float ridge = ridges(theta, r);
            float base = (.064f + .032f * sinf(theta * 4 + .41f) + .099f * ridge) * (1 - .78f * open);
            float peakAngle = theta - .047f + .0055f * sinf(r * .085f);
            float faceA = .239f - std::abs(peakAngle) * .87f - std::abs(r - 312 - .18f * r * peakAngle) / 293.f;
            float faceB = .197f - std::abs(peakAngle - .12f) * .51f - std::abs(r - 323 + 18 * peakAngle) / 266.f;
            float range = std::max(faceA, faceB) + .058f * ridge + .0078f * sinf(theta * 163 + r * .078f);
            // A broken, lower saddle under the winter sun. Its profile stays
            // below the disc and above the distant trees.
            float pass = theta + .915f;
            float saddle = .104f - .29f * std::abs(pass + .041f) - .0015f * std::abs(r - 218.f + 36 * pass);
            saddle = std::max(saddle, .089f - .26f * std::abs(pass - .069f) - .0015f * std::abs(r - 262.f));
            saddle += .044f * ridge + .0051f * sinf(121.f * theta + r * .19f);
            float slope = std::max({base + .027f, range, saddle});
            float h = slope * r * smooth(65, 180, r) - 8.f;
            Vec p = dir(theta) * r + Vec(0, h, 0);
            uint32_t k = m.vertex(p, {0, 1, 0}, 4, 1);
            if (i && j)
                m.quad(k - segments - 2, k - segments - 1, k, k - 1);
        }
}

Landscape::Landscape(const Ground& g, Canopy& canopy)
{
    wi::jobsystem::context ctx;
    wi::jobsystem::Execute(ctx, [this](auto) { mountainRange(peaks); });
    wi::jobsystem::Execute(ctx, [&](auto) { spruces(*this, g, canopy); });
    distant(forest, farForest, g);
    makeBall(sphere);
    // Nested clipmap levels. Collapse odd vertices onto their neighbours along
    // the outer rim (vertex shader) and trim the overlap in the pixel shader.
    for (int level = 0; level < levels + macroLevels; ++level)
    {
        if (level == levels)
            normalCount = uint32_t(grid.size());
        int hole = level ? across / 4 - 2 : 0;
        for (int j = 0; j < across; ++j)
            for (int i = 0; i < across; ++i)
            {
                if (i >= across / 2 - hole && i < across / 2 + hole && j >= across / 2 - hole && j < across / 2 + hole)
                    continue;
                uint32_t a = (level * (across + 1) + j) * (across + 1) + i, b = a + 1, c = a + across + 1, d = c + 1;
                if ((i + j) & 1)
                    grid.insert(grid.end(), {a, b, c, b, d, c});
                else
                    grid.insert(grid.end(), {a, b, d, a, d, c});
            }
    }
    wi::jobsystem::Wait(ctx);
}
} // namespace snow
