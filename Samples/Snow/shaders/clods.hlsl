#include "snowMaterial.hlsli"

// Newly exposed pieces have mass and cohesion. They embed in fresh snow,
// bounce on packed floors and can be kicked loose by the next contact.
RWStructuredBuffer<SnowClod> bodies : register(u0);

bool depositing(SnowClod c)
{
    return c.state == CLOD_LANDED || c.state == CLOD_ATTACHED;
}

// The solid fraction depends on the state at first contact.
float coreScale(SnowClod c)
{
    // The finer fractions collapse completely. Near the fracture size
    // a small, soft centre remains after the surrounding powder falls.
    float size = c.radius - .009 * c.seed;
    bool hinged = c.state == CLOD_ATTACHED || c.state == CLOD_LIFTING;
    float threshold = hinged || c.bond.y < 0. ? .013 : .0186;
    if (size <= threshold)
        return 0.;
    float intact = smoothstep(threshold, .029, size);
    // A flake still anchored to the wall has not been crushed by a fall.
    // The thinner ends shed more powder than the anchor. Fix that
    // budget at contact, even if a bond fails during the lift.
    return lerp(.56, .81, intact) + (hinged ? (c.bond.x != 0. ? .032 : .068) : 0.);
}

// The root pushes out. Only an unsupported end peels back towards
// the cut, after the whole slab has taken the initial load.
float fracturePhase(float remaining, float damage)
{
    return damage * smoothstep(.47 - .22 * damage, .86, 1. - remaining);
}

float2 peelVector(SnowClod c, float2 outward)
{
    float2 tangent = float2(-outward.y, outward.x);
    return min(.028, .49 * c.bond.y) * (.42 * sign(c.bond.x) * tangent - outward);
}

// Shed the outer powder before the core comes to rest. The change in
// this fraction feeds the bed and the same fraction sizes the core.
float shell(float remaining)
{
    return smoothstep(.19, 1., remaining);
}

// The bed pass distributes the friable shell along the same short
// arc as the solid centre. Integrate both at the current simulation
// step so a change of playback speed cannot release a second skirt.
float foldStep(inout SnowClod c)
{
    // During this state velocity.xz stores the full lateral stroke and
    // velocity.y the fraction of time remaining on the hinge.
    float before = c.velocity.y;
    c.velocity.y = max(0., before - dt() / (.065 + .035 * c.bond.z));
    float angle = smoothstep(0., .87, before) - smoothstep(0., .87, c.velocity.y);
    c.pos.xz += c.velocity.xz * angle;
    if (c.bond.w > 0.)
    {
        float peel = fracturePhase(c.velocity.y, c.bond.w) - fracturePhase(before, c.bond.w);
        c.pos.xz += peel * peelVector(c, normalize(c.velocity.xz));
    }
    return shell(before) - shell(c.velocity.y);
}

float foldingRadius(SnowClod c)
{
    float core = coreScale(c);
    float volume = lerp(core * core * core, 1., shell(c.velocity.y));
    return c.radius * pow(volume, 1. / 3.);
}

float supportHeight(SnowClod c)
{
    float ground = height(c.pos.xz);
    float penetration = c.radius * c.embed - c.cover;
    if (c.state != CLOD_LIFTING && c.state != CLOD_EMBEDDED)
        return ground + penetration;
    float meanHeight;
    float3 n = surfaceNormal(c.pos.xz, max(field.z, c.radius * .7), meanHeight);
    float rise = c.state == CLOD_LIFTING ? smoothstep(0., 1., c.velocity.y) : 0.;
    if (c.bond.y > 0.)
    {
        // A narrow pile of powder cannot balance a whole slab on its
        // highest grain. Use the same footprint as the contact normal.
        float pile = smoothstep(.007, .071, memoryAt(c.pos.xz).r);
        ground -= (1. - rise) * pile * clamp(.82 * (ground - meanHeight), 0., .61 * c.radius);
    }
    if (c.state == CLOD_LIFTING)
    {
        float settled = (penetration - c.radius * .081) / max(.38, n.y);
        penetration = lerp(settled, penetration - min(c.bond.y * .20, c.radius * .40), rise);
        if (c.bond.x != 0.)
        {
            // Recover the common support without reading a neighbour that
            // another compute thread may already have integrated.
            float2 outward = normalize(c.velocity.xz);
            float slip = fracturePhase(c.velocity.y, c.bond.w);
            float2 root = c.pos.xz - c.bond.x * c.seam.xy - slip * peelVector(c, outward);
            float delta = height(root) - ground;
            float tilt = clamp(delta, -.18 * c.bond.y, .18 * c.bond.y);
            float correction = clamp(delta - tilt, -.83 * c.bond.y, .83 * c.bond.y);
            ground += correction * (1. - slip) * smoothstep(.0, .74, c.velocity.y);
        }
    }
    else
    {
        // Vertical offsets alone barely penetrate the side of a steep trail.
        penetration /= max(.38, n.y);
    }
    return ground + penetration;
}

// A broken piece of the lip follows the fracture instead of sitting on
// untouched snow outside the swept radius. Locate the first point on the
// inner wall at its fracture depth, then let the same snow support it.
bool attachToLip(inout SnowClod c)
{
    float2 stepIn = c.velocity.xz * .012;
    float split = frac(9.74 * c.seed);
    // Powder fractures at the crest, along the wall and a little
    // above the intact surface, where material has folded outwards.
    float depth = c.radius * .97 + .013 * split;
    depth = lerp(depth, c.radius * .42 + .163 * split * split, mantle.z);
    float2 p = c.pos.xz - stepIn * (6. + 5. * mantle.z);
    float previous = .01;
    [loop] for (uint j = 0; j < 30; ++j)
    {
        float gap = memoryAt(p).x + depth;
        if (gap < 0.)
        {
            c.pos.xz = p - stepIn * saturate(gap / (gap - previous));
            c.embed -= .197 - .21 * mantle.z;
            return true;
        }
        previous = gap;
        p += stepIn;
    }
    // A repeat pass through packed snow may have no standing lip.
    c.embed = -.46;
    return false;
}

// The side of a deep track varies with compaction. Find the crest
// beside this fracture before placing the piece on the broken snow.
bool seatShoulder(inout SnowClod c)
{
    float2 inward = c.velocity.xz;
    float2 stepIn = inward * .012;
    float2 tangent = float2(inward.y, -inward.x);
    float2 p = c.pos.xz - stepIn * 12.;
    float split = frac(c.bond.z * 13.41);
    float depth = .012 + .074 * split * split;
    float2 crest = p;
    float high = 0.;
    float previous = .02;
    [loop] for (int j = 0; j < 27; ++j)
    {
        float level = memoryAt(p).x;
        if (level > high)
        {
            crest = p;
            high = level;
        }
        if (level < -depth)
        {
            float2 wall = p - stepIn * saturate((level + depth) / (level - previous));
            // A firm flake rotates up. Weaker folds stay wedged in
            // the broken face. Limit overhangs to the local contact.
            float fold = frac(7.37 * c.bond.z);
            float blend = smoothstep(.05, .86, fold) * smoothstep(.003, .013, high);
            float2 tip = crest - inward * min(.018, c.bond.y * .42 * fold);
            float2 span = tip - c.pos.xz;
            tip = c.pos.xz + span * min(1., .069 / max(.001, length(span)));
            c.pos.xz = lerp(wall, tip, blend);
            // The break starts in the inner face and folds out over
            // the crest. Its free edge can travel a little further.
            float freedom = (.52 + .48 * bankSlip(c.pos.xz)) * (.63 + .37 * blend);
            // Follow the contour of a bend instead of projecting the
            // slab straight across the empty trench.
            float2 slope = surfaceNormal(c.pos.xz, c.bond.y).xz;
            inward = normalize(lerp(inward, slope, .82 * saturate(dot(slope, inward))));
            tangent = float2(inward.y, -inward.x);
            c.seam.xy = tangent;
            float2 stroke = -inward * (min(.014, .31 * c.bond.y) * freedom);
            if (c.bond.x != 0.)
            {
                // Yield is local to this contact. Loading the free end over
                // a drop breaks its bond more easily than on a firm ledge.
                float2 edge = c.pos.xz + c.bond.x * tangent;
                float2 outer = stroke * .42;
                float gap = (memoryAt(c.pos.xz).r - memoryAt(edge).r) / c.bond.y;
                float bend = (memoryAt(c.pos.xz + outer).r - memoryAt(edge + outer).r) / c.bond.y;
                // Project the span onto the slope. A rising ledge shortens
                // the horizontal reach, a missing support loads the seam.
                float slopeSpan = max(abs(gap), abs(bend));
                c.bond.x *= max(.52, rsqrt(1. + 1.36 * slopeSpan * slopeSpan));
                float2 end = c.pos.xz + c.bond.x * tangent;
                float4 bed = memoryAt(end);
                float drop = saturate(max(gap, bend));
                float undercut = saturate((bed.r - memoryAt(end + inward * c.radius).r) / c.bond.y);
                float stress = .34 * freedom + .42 * drop + .36 * undercut;
                float strength = .32 + .41 * (1. - bankSlip(end)) + .18 * bed.g;
                c.bond.w = smoothstep(-.05, .29, stress - strength);
                c.pos.xz = end;
            }
            c.pos.xz -= stroke * .58;
            c.velocity.xz = stroke;
            float crush = smoothstep(.25, .92, frac(c.bond.z * 5.86));
            c.embed -= .32 * crush + .11 * c.bond.w;
            return true;
        }
        previous = level;
        p += stepIn;
    }
    c.pos.xz += c.bond.x * tangent;
    c.bond = 0;
    c.embed = -.46;
    return false;
}

Texture2D<uint> releasing : register(t7);

// Only material losing its support can shed a chip during a pivot.
// Find the break in a small patch of the wall facing the moving boot.
// Read the remaining drop, never a timer that could keep emitting.
bool scuffedFace(inout float2 p, float2 inward)
{
    float2 tangent = float2(inward.y, -inward.x);
    float best = .0015;
    float2 site = p;
    [loop] for (int j = -3; j <= 6; ++j)
    {
        [loop] for (int i = -4; i <= 4; ++i)
        {
            float2 q = p + .016 * (i * tangent - j * inward);
            int2 cell = int2(clamp(nearUV(q) * field.x, 0., field.x - 1.));
            float loss = f16tof32(releasing[cell] & 65535u);
            // Prefer a grain still perched above the sole. A deeper
            // pocket may be yielding faster but be hidden by the heel.
            float level = tracks[cell].r;
            float perch = smoothstep(-.23, -.025, level);
            float score = loss * (.31 + .87 * perch) / (1. + .069 * (i * i + j * j));
            if (score > best && level > -.27)
            {
                best = score;
                site = (float2(cell) + .5) * field.z - FIELD_SIZE * .5;
            }
        }
    }
    p = site;
    return best > .0015;
}

// Find the upper edge on the displaced surface, including on a curved front.
bool brokenFace(inout float2 p, float2 inward, float seed)
{
    float2 stepIn = inward * .012;
    p -= stepIn * 9.;
    float depth = .004 + .029 * square(frac(5.37 * seed));
    float previous = .02;
    [loop] for (int j = 0; j < 20; ++j)
    {
        float level = memoryAt(p).x;
        if (level < -depth)
        {
            p -= stepIn * saturate((level + depth) / (level - previous));
            return j > 0;
        }
        previous = level;
        p += stepIn;
    }
    return false;
}

void shedChip(inout SnowClod c)
{
    float2 p = c.pos.xz;
    float2 inward = c.velocity.xz;
    bool found;
    if (c.velocity.y > 0.)
        found = scuffedFace(p, inward);
    else
        found = brokenFace(p, inward, c.seed);
    if (!found)
    {
        c.radius = 0.;
        return;
    }
    float3 slope = surfaceNormal(p, max(.022, c.radius));
    float2 dir = normalize(inward + slope.xz * .65);
    float2 across = float2(dir.y, -dir.x);
    // Most chips roll down the cut. A few catch on a shallow shelf
    // on the outer side, where they sink into the fresh bank.
    float split = frac(13.71 * c.seed);
    float catchment = c.velocity.y < 0. ? smoothstep(.12, .78, split) : 0.;
    p -= dir * ((c.radius + .021) * catchment);
    c.pos.xz = p + dir * (.14 * c.radius);
    c.pos.y = height(p) + c.radius * (.16 + .14 * catchment);
    c.embed = .17 - .35 * c.seed + .12 * catchment;
    c.bond.y = -c.radius;
    c.state = CLOD_FALLING;
    c.velocity.xz = dir * (.084 + .45 * square(frac(17.2 * c.seed)))
                  + across * ((frac(9.33 * c.seed) - .5) * .52);
    c.velocity.xz -= dir * (.39 * catchment);
    c.velocity.y = -.36 - .63 * c.seed;
}

void disturb(inout SnowClod c)
{
    [loop] for (uint j = 0; j < uint(stampInfo.x); ++j)
    {
        Stamp s = shapes[j];
        float2 ab = s.a.w < 0 && s.a.w > -2.5 ? 0. : s.b.xz - s.a.xz;
        float t = saturate(dot(c.pos.xz - s.a.xz, ab) / max(1.e-8, dot(ab, ab)));
        float3 at = lerp(s.a.xyz, s.b.xyz, t);
        float2 gap = c.pos.xz - at.xz;
        float r = s.a.w;
        float2 axis = ab / max(.001, length(ab));
        float energy = min(1., length(motion.xyz) * .43);
        if (r < 0.)
        {
            if (r < -2.5)
            {
                r = (-s.a.w - 3.) * .62;
                energy = .52;
            }
            else
            {
                axis = float2(sin(s.b.w), cos(s.b.w));
                gap -= axis * clamp(dot(gap, axis), -.111, .13);
                r = .073;
                energy = .41;
            }
            if (c.pos.y < at.y - c.radius || c.pos.y > at.y + .66)
                continue;
        }
        else
        {
            float y = c.pos.y - at.y;
            if (abs(y) > r + c.radius)
                continue;
            r = sqrt(max(0., square(r) - y * y));
        }
        if (length(gap) > r + c.radius * (r < .18 ? .68 : 1.13))
            continue;
        // A collapsing grain under a passing leg packs into the cut.
        // Do not kick it back up as the next part of the shin arrives.
        if (c.bond.y < 0. && s.a.w < 0.)
        {
            if (length(gap) < r * .82)
                c.radius = 0;
            continue;
        }
        if (energy < .05 || length(gap) < r * (.54 + .25 * c.seed))
        {
            c.radius = 0;
            return;
        }
        float2 push = gap / max(.0001, length(gap));
        float2 dir = push * (.95 + c.seed) + axis * .56;
        c.pos.xz += push * max(0., r + c.radius - length(gap));
        if (c.state == CLOD_LIFTING)
            c.radius = foldingRadius(c);
        c.bond = 0;
        c.velocity = float3(dir.x, .68 + 1.33 * c.seed, dir.y) * energy;
        c.state = CLOD_FALLING;
        c.radius *= .87;
        break;
    }
}

[numthreads(64,1,1)]
void simulateCS(uint k : SV_DispatchThreadID)
{
    if (k >= uint(fragments.x))
        return;
    SnowClod c = bodies[k];
    if (c.radius <= 0.)
        return;
    if (c.state == CLOD_LIFTING)
    {
        // The bed has already received this frame's share of the skirt.
        foldStep(c);
        c.pos.y = supportHeight(c);
        if (c.velocity.y <= 0.)
        {
            c.state = CLOD_ATTACHED;
            c.velocity = 0;
        }
    }
    if (depositing(c))
    {
        // The last transfer leaves a core that can be kicked loose again.
        c.radius *= coreScale(c);
        if (c.radius <= 0)
        {
            bodies[k] = c;
            return;
        }
        c.embed -= c.state == CLOD_ATTACHED ? .081 : .107;
        c.state = CLOD_EMBEDDED;
    }
    if (c.state == CLOD_LIP || c.state == CLOD_BANK || c.state == CLOD_SHOULDER)
    {
        bool attached = false;
        if (c.state == CLOD_LIP)
            attached = attachToLip(c);
        else if (c.state == CLOD_SHOULDER)
            attached = seatShoulder(c);
        if (attached && c.state == CLOD_SHOULDER)
        {
            c.state = CLOD_LIFTING;
            c.velocity.y = 1.;
        }
        else
        {
            c.velocity = 0;
            c.state = attached ? CLOD_ATTACHED : CLOD_LANDED;
        }
        c.pos.y = supportHeight(c);
    }
    else if (c.state == CLOD_RAVEL)
        shedChip(c);
    else if (c.state == CLOD_EJECTED)
        c.state = CLOD_FALLING;
    else if (stampInfo.x > .5)
        disturb(c);
    if (c.state == CLOD_LIFTING && c.bond.x != 0. && c.velocity.y >= .75)
    {
        // A boot can remove support after first contact. Measure
        // stretch only while the faces still share the same stroke.
        float2 root = c.pos.xz - c.bond.x * c.seam.xy;
        float span = length(float2(c.bond.x, height(root) - height(c.pos.xz)));
        float strain = smoothstep(.94, 1.36, span / c.bond.y);
        c.bond.w = max(c.bond.w, strain);
    }
    if (c.state == CLOD_EMBEDDED && c.radius > 0.)
    {
        c.cover += field.w * (.72 + .28 * c.seed);
        float floorY = supportHeight(c);
        if (floorY < c.pos.y - max(.025, c.radius) && stampInfo.x > .5)
        {
            if (c.bond.y >= 0.)
                c.bond = 0;
            c.state = CLOD_FALLING;
        }
        else
            c.pos.y = floorY;
    }
    if (c.state == CLOD_FALLING && c.radius > 0.)
    {
        uint steps = clamp(uint(ceil(dt() * 120.)), 1u, 8u);
        float h = dt() / steps;
        [loop] for (uint i = 0; i < steps; ++i)
        {
            c.velocity *= exp(-.92 * h);
            c.velocity += h * float3(windAxis.x * weather.x * .27, -9.81, windAxis.y * weather.x * .27);
            c.roll += h * min(27., (2.1 + .26 * length(c.velocity) / c.radius)) * (.44 + .67 * c.seed);
            c.pos += h * c.velocity;
            float floorY = supportHeight(c);
            if (c.pos.y > floorY)
                continue;
            c.pos.y = floorY;
            float3 n = surfaceNormal(c.pos.xz, max(field.z * 1.3, c.radius * .92));
            float incoming = max(0., -dot(c.velocity, n));
            float3 tangent = c.velocity + incoming * n;
            float hard = memoryAt(c.pos.xz).g;
            if (c.bond.y < 0.)
            {
                // Inelastic contact with the steep face: slip down into
                // the trough instead of bouncing off a sharp grain.
                if (n.y > .34 + .41 * c.seed || c.bond.w > .074 || incoming > 1.68)
                {
                    c.state = CLOD_LANDED;
                    c.velocity = 0.;
                    break;
                }
                c.bond.w += h;
                c.velocity = tangent * exp(-h * 13.5);
                c.velocity.y = min(c.velocity.y, 0.);
            }
            else if (incoming > 1.18)
            {
                c.velocity = tangent * .45 + n * incoming * (.149 + .11 * hard);
                c.embed = min(c.embed, .05) - .041;
            }
            else if (n.y < .49 - .34 * c.seed || length(tangent) > 1.09)
                c.velocity = tangent * exp(-h * 13.8);
            else
            {
                c.velocity = 0;
                c.state = CLOD_LANDED;
                break;
            }
        }
    }
    if (c.cover > c.radius * 1.64 || maxAbs(c.pos.xz) > FIELD_SIZE * .5 - .14)
        c.radius = 0;
    bodies[k] = c;
}

struct LumpVertex
{
    float4 pos, normal, detail;
};

StructuredBuffer<LumpVertex> form : register(t7);
StructuredBuffer<SnowClod> fragmentsIn : register(t8);

struct Bed
{
    float4 clip : SV_Position;
    float2 local : TEXCOORD0;
    nointerpolation float4 weight : TEXCOORD1;
};

Bed bedVS(uint id : SV_VertexID, uint k : SV_InstanceID)
{
    const float2 corners[6] = {float2(-1, -1), float2(1, -1), float2(1, 1),
                               float2(-1, -1), float2(1, 1),  float2(-1, 1)};
    SnowClod c = fragmentsIn[k];
    Bed o = (Bed)0;
    if (c.radius <= .003 || (!depositing(c) && (c.state != CLOD_LIFTING || dt() <= 0. || shell(c.velocity.y) <= 0.)))
    {
        o.clip = float4(0, 0, -1, 1);
        return o;
    }
    o.local = corners[id];
    float share = 1.;
    float wake = -1.;
    if (c.state == CLOD_LIFTING)
    {
        float2 start = c.pos.xz;
        wake = c.velocity.y;
        share = foldStep(c);
        c.pos.xz = (start + c.pos.xz) * .5;
    }
    float spread = max(field.z * 1.53, c.radius * 1.83);
    // Crushed crystals fill the downhill side, widening the support
    // under a piece sheared from a bank instead of making it hover.
    float3 slope = surfaceNormal(c.pos.xz, max(field.z, c.radius));
    float2 bed = c.pos.xz + slope.xz * (.42 * c.radius);
    float2 footprint = o.local * spread;
    if (c.state == CLOD_LIFTING)
    {
        // Leave part of the powder across the seam. Stretch the footprint
        // along the rim at constant area, even where it changes direction.
        float2 t = c.seam.xy;
        float hold = 1. - c.bond.w;
        bed -= t * (.21 * c.bond.x * hold);
        float2 along = t * dot(footprint, t);
        float stretch = 1. + .17 * hold;
        footprint = along * stretch + (footprint - along) / stretch;
    }
    o.clip = float4((bed + footprint) * float2(2, -2) / FIELD_SIZE, .5, 1);
    // Compress the leading side on landing. A rounded core is surrounded
    // by a shallow skirt of crushed crystals, continuous with the ground.
    float retained = coreScale(c);
    float crushed = 1. - retained * retained * retained;
    o.weight = float4((3.15 + 1.17 * (1. - slope.y)) * crushed * c.radius * square(c.radius / spread),
                      c.seed, share, wake);
    return o;
}

float4 bedPS(Bed i) : SV_Target
{
    float h = 1. - dot(i.local, i.local);
    clip(h);
    float seed = i.weight.y * 43.;
    float2 q = i.local;
    float2 axis = float2(cos(seed), sin(seed));
    float lobe = dot(q, axis);
    float2 p = q + lobe * axis * (.36 - .74 * i.weight.y);
    float piece = noise(p * 2.26 + seed);
    float grit = noise(turn(p) * 5.57 - seed);
    float r2 = dot(p, p);
    float core = saturate(1. - 2.48 * r2 + .31 * piece + .14 * grit);
    float lip = saturate(1. - 1.07 * r2 + .17 * piece);
    float rounded = (.8 * sqrt(core) + .43 * lip * lip) * (1. + .17 * grit) * smoothstep(0., .5, h);
    float rise = i.weight.x * rounded * i.weight.z;
    // An impact restarts settling. A folding edge only wakes the cells
    // receiving powder and spends its remaining time on the same hinge.
    float wake = i.weight.w < 0. ? 1. : i.weight.w * smoothstep(.003, .13, rise / max(dt(), 1.e-5));
    return float4(rise, .49 * core * i.weight.z, rise * 39., wake);
}

struct Piece
{
    float4 clip : SV_Position;
    float3 position : TEXCOORD0;
    float3 normal : TEXCOORD1;
    float3 local : TEXCOORD2;
    nointerpolation float4 material : TEXCOORD3;
};

float3 rotatePiece(float3 p, float3 axis, float2 s)
{
    return p * s.y + cross(axis, p) * s.x + axis * (dot(axis, p) * (1. - s.y));
}

Piece clodVS(uint id : SV_VertexID, uint k : SV_InstanceID)
{
    SnowClod c = fragmentsIn[k];
    Piece o = (Piece)0;
    if (c.state == CLOD_LIFTING)
        c.radius = foldingRadius(c);
    float r = c.radius * layerAt(DEFORM, c.pos.xz);
    if (r < .00043)
    {
        o.clip = float4(0, 0, -1, 1);
        return o;
    }
    LumpVertex node = form[id + CLOD_VERTICES * min(uint(c.seed * CLOD_SHAPES), uint(CLOD_SHAPES - 1))];
    // A neighbouring fracture may use extra slots. Keep this piece's
    // orientation tied to its material, independently of the ring index.
    float3 axis = normalize(rand3(asuint(c.seed) ^ 7111u) - .5);
    float2 spinAngle;
    sincos(c.roll, spinAngle.x, spinAngle.y);
    float rounding = smoothstep(.08, 1.26, c.cover / c.radius);
    bool seated = c.state == CLOD_EMBEDDED || c.state == CLOD_LIFTING || depositing(c);
    // Crush the tips at contact. Accumulation softens the whole piece.
    float4 bed = seated ? memoryAt(c.pos.xz) : 0.;
    float crust = bed.a;
    float block = seated ? smoothstep(.024, .053, r) * crust * (1. - rounding) : 0.;
    float slab = c.bond.y > 0. ? smoothstep(.009, .032, r) * (1. - rounding) : 0.;
    float soft = seated ? lerp(.33 + .17 * crust - .40 * max(block, .58 * slab), .84, rounding) : .84 * rounding;
    if (c.bond.y < 0.)
        soft = max(soft, .24 + .27 * c.seed);
    float3 shape = lerp(node.pos.xyz, normalize(node.pos.xyz) * .91, soft);
    o.local = shape;
    float3 outward = rotatePiece(shape, axis, spinAngle);
    float3 normal = normalize(lerp(rotatePiece(node.normal.xyz, axis, spinAngle), normalize(outward), soft));
    if (seated)
    {
        // Re-evaluate the support against the fine surface for drawing
        // only. Re-kicks and landings continue to use the physical bed.
        c.pos.y = supportHeight(c);
        if (c.bond.y > 0. && (c.state == CLOD_LIFTING || c.bond.w > 0.))
        {
            // Tip the entire slab out around its shared tangent. A broken
            // end can then turn into the cut about that same axis.
            float remaining = c.state == CLOD_LIFTING ? c.velocity.y : 0.;
            float tilt = .31 * smoothstep(0., .87, remaining) + .62 * fracturePhase(remaining, c.bond.w);
            float3 hinge = float3(c.seam.x, 0, c.seam.y);
            float2 angle;
            sincos(tilt, angle.x, angle.y);
            outward = rotatePiece(outward, hinge, angle);
            normal = rotatePiece(normal, hinge, angle);
        }
        float3 bank = surfaceNormal(c.pos.xz, max(field.z, r));
        // A plate at the lip bears on the shelf as well as the cut.
        // Spread its foot across the shoulder even beside a steep wall.
        float shelf = slab * smoothstep(-.075, .022, bed.r);
        bank = normalize(lerp(bank, float3(0, 1, 0), .54 * shelf));
        // Soften the join with a skirt of crushed crystals around the foot
        // of the surviving core. Leave its broken silhouette above intact.
        float rise = dot(outward, bank);
        // Broken plates overlap the side of the bank with a wide foot.
        // Compress along the bank normal and preserve the original volume.
        float banked = smoothstep(.82, .37, bank.y);
        float flatten = block * (.08 + .287 * frac(c.seed * 13.41));
        flatten += slab * (.13 * (1. - c.bond.w) + .094 * banked);
        float tall = 1. - flatten;
        float wide = rsqrt(tall);
        outward = outward * wide + bank * (rise * (tall - wide));
        normal = normalize(normal + bank * (dot(normal, bank) * (wide / tall - 1.)));
        float fill = smoothstep(.89, -.38, rise);
        outward += (outward - bank * (rise * tall)) * (lerp(.24, .42, saturate(1. - bank.y)) * fill);
        float seat = lerp(-.22, .065, banked) * (1. - rounding) * crust;
        outward += bank * (seat - .14 * fill - .154 * slab * banked);
        if (c.bond.y > 0.)
        {
            // A rounded bevel where two lobes used to meet. Keep the
            // powder skirt joined and let snowfall soften the exposed cut.
            float3 side = float3(c.seam.x, 0, c.seam.y);
            float along = dot(outward, side);
            float face = along < 0. ? c.seam.z : c.seam.w;
            if (face > 0.)
            {
                side *= sign(along);
                float excess = abs(along) - .88 * face / r - .039;
                float bevel = sqrt(excess * excess + .024);
                float weight = (1. - .82 * fill) * (1. - rounding);
                outward -= side * (.44 * weight * (excess + bevel));
                normal = normalize(lerp(normal, side, .39 * weight * (1. + excess / bevel)));
            }
        }
        normal = normalize(lerp(normal, bank, fill * .73));
    }
    o.position = c.pos + outward * r;
    o.normal = normal;
    o.clip = project(o.position);
    o.material = float4(r, c.seed, seated ? 1. : 0., slab);
    return o;
}

Piece clodDepthVS(uint id : SV_VertexID, uint k : SV_InstanceID)
{
    Piece o = clodVS(id, k);
    if (o.clip.z >= 0)
        o.clip = shadowClip(o.position);
    return o;
}

void depthPS(Piece i) {}

float4 clodPS(Piece i) : SV_Target
{
    float3 pos = i.position;
    float3 n = normalize(i.normal);
    float3 bank = surfaceNormal(pos.xz, field.z);
    float gap = (pos.y - height(pos.xz)) * max(.34, bank.y);
    // The thin skirt on a folded plate shares the normal and light of
    // the bank until the broken face clears the surrounding powder.
    float exposed = smoothstep(-.001, i.material.x * (.52 + .31 * i.material.w), gap);
    n = normalize(lerp(bank, n, .04 + .96 * exposed));
    float3 local = i.local * i.material.x + i.material.y * 8.;
    // Once a piece sticks, continue the bank's grain across its base.
    float seated = i.material.z;
    return snowMaterial(pos, n, uint2(i.clip.xy), lerp(local, pos, seated), exposed, seated, i.material.x, pos.xz);
}
