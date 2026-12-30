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
    float threshold = hinged ? .013 : .0186;
    if (size <= threshold)
        return 0.;
    float intact = smoothstep(threshold, .029, size);
    // A flake still anchored to the wall has not been crushed by a fall.
    return lerp(.56, .81, intact) + (hinged ? .068 : 0.);
}

// The bed pass distributes the friable shell along the same short
// arc as the solid centre. Integrate both at the current simulation
// step so a change of playback speed cannot release a second skirt.
float foldStep(inout SnowClod c)
{
    // During this state velocity.xz stores the full lateral stroke and
    // velocity.y the fraction of time remaining on the hinge.
    float before = c.velocity.y;
    c.velocity.y = max(0., before - dt() / (.064 + .051 * c.seed));
    float angle = smoothstep(0., .87, before) - smoothstep(0., .87, c.velocity.y);
    c.pos.xz += c.velocity.xz * angle;
    return smoothstep(0., 1., before) - smoothstep(0., 1., c.velocity.y);
}

float foldingRadius(SnowClod c)
{
    float core = coreScale(c);
    float volume = lerp(core * core * core, 1., smoothstep(0., 1., c.velocity.y));
    return c.radius * pow(volume, 1. / 3.);
}

float supportHeight(SnowClod c)
{
    float penetration = c.radius * c.embed - c.cover;
    if (c.state == CLOD_LIFTING)
    {
        float rise = smoothstep(0., 1., c.velocity.y);
        float3 n = surfaceNormal(c.pos.xz, max(field.z, c.radius * .7));
        float settled = (penetration - c.radius * .081) / max(.38, n.y);
        penetration = lerp(settled, penetration - c.radius * 1.28, rise);
    }
    if (c.state == CLOD_EMBEDDED)
    {
        // Vertical offsets alone barely penetrate the side of a steep trail.
        float3 n = surfaceNormal(c.pos.xz, max(field.z, c.radius * .7));
        penetration /= max(.38, n.y);
    }
    return height(c.pos.xz) + penetration;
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
    float2 stepIn = c.velocity.xz * .012;
    float2 p = c.pos.xz - stepIn * 12.;
    float split = frac(c.seed * 13.41);
    float depth = .025 + .118 * split * split;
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
            float fold = frac(7.37 * c.seed);
            float blend = smoothstep(.05, .86, fold) * smoothstep(.005, .020, high);
            float2 tip = crest - c.velocity.xz * min(.018, c.radius * .42 * fold);
            float2 span = tip - c.pos.xz;
            tip = c.pos.xz + span * min(1., .069 / max(.001, length(span)));
            c.pos.xz = lerp(wall, tip, blend);
            // The break starts in the inner face and folds out over
            // the crest. Its free edge can travel a little further.
            float freedom = (.52 + .48 * bankSlip(c.pos.xz)) * (.63 + .37 * blend);
            float2 stroke = -c.velocity.xz * (min(.037, .60 * c.radius) * freedom);
            c.pos.xz -= stroke * .58;
            c.velocity.xz = stroke;
            c.embed -= .32 * smoothstep(.25, .92, frac(c.seed * 5.86));
            return true;
        }
        previous = level;
        p += stepIn;
    }
    c.embed = -.46;
    return false;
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
    else if (c.state == CLOD_EJECTED)
        c.state = CLOD_FALLING;
    else if (stampInfo.x > .5)
        disturb(c);
    if (c.state == CLOD_EMBEDDED && c.radius > 0.)
    {
        c.cover += field.w * (.72 + .28 * c.seed);
        float floorY = supportHeight(c);
        if (floorY < c.pos.y - max(.025, c.radius) && stampInfo.x > .5)
            c.state = CLOD_FALLING;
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
            if (incoming > 1.18)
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
    nointerpolation float3 weight : TEXCOORD1;
};

Bed bedVS(uint id : SV_VertexID, uint k : SV_InstanceID)
{
    const float2 corners[6] = {float2(-1, -1), float2(1, -1), float2(1, 1),
                               float2(-1, -1), float2(1, 1),  float2(-1, 1)};
    SnowClod c = fragmentsIn[k];
    Bed o = (Bed)0;
    if (c.radius <= .003 || (!depositing(c) && (c.state != CLOD_LIFTING || dt() <= 0.)))
    {
        o.clip = float4(0, 0, -1, 1);
        return o;
    }
    o.local = corners[id];
    float share = 1.;
    if (c.state == CLOD_LIFTING)
    {
        float2 start = c.pos.xz;
        share = foldStep(c);
        c.pos.xz = (start + c.pos.xz) * .5;
    }
    float spread = max(field.z * 1.53, c.radius * 1.83);
    // Crushed crystals fill the downhill side, widening the support
    // under a piece sheared from a bank instead of making it hover.
    float3 slope = surfaceNormal(c.pos.xz, max(field.z, c.radius));
    float2 bed = c.pos.xz + slope.xz * (.42 * c.radius);
    o.clip = float4((bed + o.local * spread) * float2(2, -2) / FIELD_SIZE, .5, 1);
    // Compress the leading side on landing. A rounded core is surrounded
    // by a shallow skirt of crushed crystals, continuous with the ground.
    float retained = coreScale(c);
    float crushed = 1. - retained * retained * retained;
    o.weight = float3((3.15 + 1.17 * (1. - slope.y)) * crushed * c.radius * square(c.radius / spread), c.seed, share);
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
    return float4(rise, .49 * core * i.weight.z, rise * 39., 1);
}

struct Piece
{
    float4 clip : SV_Position;
    float3 position : TEXCOORD0;
    float3 normal : TEXCOORD1;
    float3 local : TEXCOORD2;
    nointerpolation float3 material : TEXCOORD3;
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
    float crust = seated ? memoryAt(c.pos.xz).a : 0.;
    float block = seated ? smoothstep(.024, .053, r) * crust * (1. - rounding) : 0.;
    float soft = seated ? lerp(.33 + .17 * crust - .40 * block, .84, rounding) : .84 * rounding;
    float3 shape = lerp(node.pos.xyz, normalize(node.pos.xyz) * .91, soft);
    o.local = shape;
    float3 outward = rotatePiece(shape, axis, spinAngle);
    float3 normal = normalize(lerp(rotatePiece(node.normal.xyz, axis, spinAngle), normalize(outward), soft));
    if (seated)
    {
        // Re-evaluate the support against the fine surface for drawing
        // only. Re-kicks and landings continue to use the physical bed.
        c.pos.y = supportHeight(c);
        float3 bank = surfaceNormal(c.pos.xz, max(field.z, r));
        // Soften the join with a skirt of crushed crystals around the foot
        // of the surviving core. Leave its broken silhouette above intact.
        float rise = dot(outward, bank);
        // Broken plates overlap the side of the bank with a wide foot.
        // Compress along the bank normal and preserve the original volume.
        float flatten = block * (.08 + .287 * frac(c.seed * 13.41));
        float tall = 1. - flatten;
        float wide = rsqrt(tall);
        outward = outward * wide + bank * (rise * (tall - wide));
        normal = normalize(normal + bank * (dot(normal, bank) * (wide / tall - 1.)));
        float fill = smoothstep(.89, -.38, rise);
        outward += (outward - bank * rise) * (lerp(.24, .45, saturate(1. - bank.y)) * fill);
        float banked = smoothstep(.82, .37, bank.y);
        outward += bank * (lerp(-.22, .065, banked) * (1. - rounding) * crust - .14 * fill);
        normal = normalize(lerp(normal, bank, fill * .73));
    }
    o.position = c.pos + outward * r;
    o.normal = normal;
    o.clip = project(o.position);
    o.material = float3(r, c.seed, seated ? 1. : 0.);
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
    float exposed = smoothstep(-.001, i.material.x * .52, gap);
    n = normalize(lerp(bank, n, .04 + .96 * exposed));
    float3 local = i.local * i.material.x + i.material.y * 8.;
    // Once a piece sticks, continue the bank's grain across its base.
    float seated = i.material.z;
    return snowMaterial(pos, n, uint2(i.clip.xy), lerp(local, pos, seated), exposed, seated, i.material.x);
}
