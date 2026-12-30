#include "Simulation.h"

namespace snow
{
void Canopy::reset()
{
    for (auto& b : limbs)
    {
        b.load = b.previous = 1;
        b.released = -10;
        b.kick = 0;
    }
}

XMFLOAT2 Bough::pose(float now) const
{
    // A branch carrying less snow hangs higher. The initial deflection
    // and recoil are local to the branch that lost its load.
    float age = std::max(0.f, now - released);
    float cover = mix(previous, load, smooth(.014f, .156f, age));
    float flex = .207f * (1 - cover);
    if (age < 1.18f)
        flex -= kick * expf(-5.4f * age) * sinf((17.f + 4.f * delay) * age);
    return {cover, flex};
}

namespace
{
// Keep the twig axes coincident with branchVS, including wind and
// the load-dependent rest angle. These axes serve both the contact
// test and the emitter as each bough springs up.
struct Axes
{
    Vec origin, x, y, z;
    Axes(const Bough& b, const Simulation& sim)
    {
        float wind = .008f * sinf(1.67f * sim.time + b.angle * 4 + b.origin.y) * (1 + .44f * sim.wind);
        float pitch = b.dip - b.pose(sim.time).y - .19f * (1 - sim.layers[COVER]) + wind;
        float c = cosf(b.angle), s = sinf(b.angle), a = cosf(pitch), d = sinf(pitch);
        origin = b.origin;
        x = Vec(c * a, -d, s * a) * b.span;
        y = Vec(c * d, a, s * d) * b.span;
        z = Vec(-s, 0, c) * b.span;
    }

    Vec world(Vec p) const { return origin + x * p.x + y * p.y + z * p.z; }
};

Vec nearest(Vec a, Vec b, Vec target)
{
    Vec delta = b - a;
    return a + delta * sat(dot(target - a, delta) / std::max(1.e-9f, dot(delta, delta)));
}

// Distance from the twig to the axis of an upright capsule. If the
// projection in XZ misses the vertical interval, test its closest cap.
// Setting size to zero gives the same contact test for the ball.
float separation2(Vec a, Vec b, Vec base, float size)
{
    Vec v = b - a;
    float t = sat(dot(flat(base - a), v) / std::max(1.e-9f, dot(flat(v), v)));
    Vec delta = a + v * t - base;
    if (delta.y < 0 || delta.y > size)
    {
        base.y += delta.y > size ? size : 0;
        delta = nearest(a, b, base) - base;
    }
    else
        delta.y = 0;
    return dot(delta, delta);
}
} // namespace

void Simulation::shed(Bough& limb, float delay, float strength, const Vec* contact)
{
    Axes basis(limb, *this);
    limb.previous = limb.load;
    // A brushing body strips the contacted bough. A shake leaves
    // more of the packed underside on shallow, sheltered branches.
    float shelter = 1 - smooth(-.12f, .91f, limb.dip);
    float grip = smooth(.26f, .79f, .35f * sat(limb.weight) + .65f * shelter);
    float retained = contact ? .058f : .071f + .515f * grip;
    limb.load *= retained;
    limb.released = time + delay;
    float released = limb.previous - limb.load;
    limb.kick = (.075f + .084f * strength) * released;
    float visible = limb.previous * limb.weight * layers[COVER];
    float load = released * limb.weight * layers[COVER];
    if (visible < .13f || layers[POWDER] < .01f)
        return;

    // Sample the axes that actually carry a snow mesh. A brushing
    // shoulder frees the nearest clusters first. A trunk impact
    // propagates through the whorls, upward and then outward.
    if (contact)
    {
        powderTime = std::max(powderTime, 1.65f);
        powderCentre = {contact->x, ground.height(*contact) + .21f, contact->z};
    }
    Random local{unsigned(limb.delay * 2933797) + 580171u};
    Vec radial{cosf(limb.angle), 0, sinf(limb.angle)};
    const float source = contact ? PARTICLE_TWIG : PARTICLE_CROWN;
    for (const auto& tip : canopy.forms[limb.kind])
    {
        if (tip.width == 0 || particles.size() >= maxParticles)
            continue;
        Vec p = basis.world(tip.snow);
        float above = p.y - ground.height(p);
        if (above < .07f)
            continue;
        float proximity = contact ? 1 - smooth(.21f, 1.39f, length(p - *contact)) : 0;
        float r = tip.width * std::clamp(sqrtf(limb.span), .50f, 1.71f) * sqrtf(load);
        float amount = sat(r * 10.f) * (.58f + .42f * strength);
        int count = int((contact ? 24.f + proximity * 113.f : 14.f) * amount + local());
        float start = delay + (contact ? .092f * (1 - proximity) : .064f * tip.snow.x);
        Vec impulse = radial * (local.range(.13f, .64f) + .72f * proximity);
        float cloud = .135f + proximity * .064f;
        for (int i = 0; i < count && particles.size() < maxParticles; ++i)
        {
            float u = local();
            float type = u < cloud ? 2.f : u < cloud + .151f ? 1.f : 0.f;
            bool fine = type == 2;
            float size;
            if (fine)
                size = local.range(.101f, .285f) * (1 + proximity * .32f);
            else if (type == 1)
                size = std::min(.056f, r * local.range(.17f, .81f) * (1 + .11f * proximity));
            else
                size = local.range(.0019f, .009f + proximity * .0035f);
            Vec pos = mix(p, basis.world(tip.middle), local() * (.94f - proximity * .49f));
            pos = pos + dir(local() * tau) * (r * local());
            pos.y += (local() - .56f) * r;
            Vec v = impulse + dir(local() * tau) * local.range(.09f, fine ? .87f : 1.54f);
            if (type == 1)
                v = v + radial * proximity * (.58f + .28f * (1 - u));
            v.y = fine ? local.range(-1.33f, .21f) : local.range(-1.68f, .23f);
            float lag = start + local.range(.0f, .096f) + (fine ? .035f : 0.f);
            float life = (fine ? .52f : .91f) + sqrtf(above) * (fine ? .48f : .68f) + local() * .41f;
            particles.push_back({pos, size, v, -lag, life, local(), type, source});
        }
    }
}

void Simulation::brushBranches(Vec base, float height, float radius, float speed)
{
    if (layers[COVER] < .1f)
        return;
    for (size_t i = 0; i < ground.trees.size(); ++i)
    {
        auto& tree = ground.trees[i];
        const auto& crown = canopy.crowns[i];
        if (sq(base.x - tree.x) + sq(base.z - tree.z) > sq(crown.reach + radius))
            continue;
        for (size_t j = crown.first; j < crown.end; ++j)
        {
            auto& limb = canopy.limbs[j];
            if (limb.load < .35f || limb.weight * limb.load < .13f || time - limb.released < 1.5f)
                continue;
            Vec delta = limb.origin - base;
            delta.y -= std::clamp(delta.y, 0.f, height);
            if (dot(delta, delta) > sq(limb.span * 1.38f + radius))
                continue;
            Axes basis(limb, *this);
            for (const auto& twig : canopy.forms[limb.kind])
            {
                Vec start = basis.world(twig.start), middle = basis.world(twig.middle), end = basis.world(twig.end);
                float r2 = sq(radius + limb.span * std::max(.039f, twig.width));
                if (separation2(start, middle, base, height) > r2 && separation2(middle, end, base, height) > r2)
                    continue;
                Vec contact = base;
                contact.y += std::clamp(middle.y - base.y, 0.f, height);
                shed(limb, 0.f, sat(.32f + speed * .24f), &contact);
                tree.hit = time;
                tree.load = std::min(tree.load, limb.load);
                break;
            }
        }
    }
}

// K can reach a low bough as well as a trunk. The background
// glTF forest has no collision shapes.
Simulation::Grip Simulation::handhold(Vec feet) const
{
    Grip closest;
    float best = 1.f;
    Vec base = feet + Vec(0, 1.32f, 0);
    for (size_t i = 0; i < ground.trees.size(); ++i)
    {
        const auto& tree = ground.trees[i];
        const auto& crown = canopy.crowns[i];
        Vec trunk = {tree.x, base.y, tree.z};
        if (length(trunk - base) > crown.reach + 1.f)
            continue;
        // Prefer a twig at chest height with space to bend the elbow.
        // In particular, avoid gripping a needle inside the parka.
        Vec radial = unit(trunk - base);
        auto consider = [&](Vec p, size_t j) {
            Vec offset = p - base;
            if (dot(offset, offset) > sq(.81f))
                return;
            Vec error = offset - radial * .61f;
            float score = dot(flat(error), error) + .54f * sq(offset.y);
            if (score < best)
            {
                best = score;
                closest = {p, i, j};
            }
        };
        consider(trunk - radial * .17f + Vec(0, .13f, 0), size_t(-1));
        Vec goal = base + radial * .6f;
        for (size_t j = crown.first; j < crown.end; ++j)
        {
            const auto& limb = canopy.limbs[j];
            if (length(limb.origin - base) > .81f + limb.span * 1.38f)
                continue;
            Axes basis(limb, *this);
            for (const auto& tip : canopy.forms[limb.kind])
            {
                Vec a = basis.world(tip.start), b = basis.world(tip.middle), c = basis.world(tip.end);
                consider(nearest(a, b, goal), j);
                consider(nearest(b, c, goal), j);
                consider(c, j);
            }
        }
    }
    return closest;
}

bool Simulation::canShake(size_t i) const
{
    if (i >= TREE_COUNT || layers[COVER] < .1f)
        return false;
    const auto& crown = canopy.crowns[i];
    for (size_t j = crown.first; j < crown.end; ++j)
    {
        const auto& limb = canopy.limbs[j];
        if (limb.load >= .63f && limb.weight * limb.load >= .13f && time - limb.released >= 1.5f)
            return true;
    }
    return false;
}

bool Simulation::unload(size_t i, size_t touched)
{
    if (!canShake(i))
        return false;
    auto& tree = ground.trees[i];
    const auto& crown = canopy.crowns[i];
    for (size_t j = crown.first; j < crown.end; ++j)
    {
        auto& limb = canopy.limbs[j];
        if (limb.load >= .63f && time - limb.released >= 1.5f)
            shed(limb, j == touched ? 0.f : limb.delay, 1.f, nullptr);
        else if (j == touched && time - limb.released > .35f)
        {
            // Even a bare branch flexes in the hand.
            limb.previous = limb.load;
            limb.released = time;
            limb.kick = .14f;
        }
        tree.load = std::min(tree.load, limb.load);
    }
    tree.hit = time;
    return true;
}
} // namespace snow
