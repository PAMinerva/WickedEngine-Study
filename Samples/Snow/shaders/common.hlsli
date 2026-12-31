#ifndef SNOW_COMMON
#define SNOW_COMMON
// Wicked's DX12 backend reads the root signature from each compiled shader.
#if defined(__hlsl_dx_compiler) && !defined(__spirv__)
#include "globals.hlsli"
#endif
#include "SnowCommon.h"

static const float PI_S = 3.14159265359;
static const float TAU = 6.28318530718;
static const float2 windAxis = float2(.93, -.37);
static const float3 airSize = float3(AIR_WIDTH, AIR_HEIGHT, AIR_WIDTH);
SamplerState linearClamp : register(s0);
SamplerState anisoWrap : register(s1);
#ifdef SNOW_SURFACE
Texture2D<float4> snowAlbedo : register(t12);
Texture2D<float> snowRelief : register(t13);
Texture2D<float4> snowTangent : register(t14);
#endif
Texture2D<float> baseFine : register(t0);
Texture2D<float> baseWide : register(t1);
Texture2D<float4> tracks : register(t2);
Texture2D<float4> lighting : register(t3);
Texture2D<float> spruceDepth : register(t4);
#ifdef SNOW_BED
Texture2D<float4> cavityLight : register(t5);
#else
Texture3D<float4> vapor : register(t5);
#endif
Texture2D<float> zBuffer : register(t9);
Texture2D<float4> hdr : register(t10);
Texture2D<float> coating : register(t15);

float layer(uint i)
{
    return layers[i >> 2][i & 3];
}

float layerAt(uint i, float2 p)
{
    if (revealRing.w != float(i))
        return layer(i);
    float r = distance(p, revealRing.xy);
    return layer(i) * smoothstep(.75, 1.3, revealRing.z / max(.001, r));
}

float square(float x)
{
    return x * x;
}

float maxAbs(float2 p)
{
    return max(abs(p.x), abs(p.y));
}

float lum(float3 c)
{
    return dot(float3(.2126, .7152, .0722), c);
}

float3 mono(float3 c)
{
    return lerp(lum(c).xxx, c, layer(SKYLIGHT));
}

float3 sunColor()
{
    return mono(sunlight.rgb);
}

float3 ambient()
{
    return mono(skyLight.rgb);
}

float3 sun()
{
    return sunDir.xyz;
}

float3 eye()
{
    return eyeTime.xyz;
}

float clockTime()
{
    return eyeTime.w;
}

float dt()
{
    return forwardDt.w;
}

float3 ray(float2 uv)
{
    float2 xy = float2(2, -2) * uv + float2(-1, 1);
    return forwardDt.xyz + rightTan.xyz * (xy.x * rightTan.w) + upTan.xyz * (xy.y * upTan.w);
}

float4 project(float3 p)
{
    return mul(viewProjection, float4(p, 1));
}

float2 texcoord(float4 clip)
{
    return clip.xy / clip.w * float2(.5, -.5) + .5;
}

float linearDepth(float z)
{
    return .015 / max(1.e-7, z * (1. - .015 / 620.) + .015 / 620.);
}

float sceneZ(float2 uv)
{
    return linearDepth(zBuffer.Load(int3(clamp(int2(uv * viewport.xy), 0, int2(viewport.xy) - 1), 0)));
}

// lowbias32 (Chris Wellons, public domain), for stable world-space grains.
uint scramble(uint x)
{
    x ^= x >> 16;
    x *= 0x7feb352du;
    x ^= x >> 15;
    x *= 0x846ca68bu;
    x ^= x >> 16;
    return x;
}

float random01(uint seed)
{
    return float(scramble(seed) >> 8) / 16777216.;
}

uint id2(int2 cell)
{
    return uint(cell.x) * 73856093u ^ uint(cell.y) * 19349663u;
}

float2 rand2(uint s)
{
    return float2(random01(s), random01(s + 179u));
}

float3 rand3(uint s)
{
    return float3(rand2(s), random01(s + 7241u));
}

float noise(float2 p)
{
    int2 cell = int2(floor(p));
    float2 f = frac(p);
    f = f * f * (3 - 2 * f);
    return lerp(lerp(random01(id2(cell)), random01(id2(cell + int2(1, 0))), f.x),
                lerp(random01(id2(cell + int2(0, 1))), random01(id2(cell + 1)), f.x), f.y)
               * 2
           - 1;
}

// Smooth crystal aggregates and their analytic gradient in the volume of
// the snow. xyz is the gradient in lattice units, w the noise in [-1, 1].
float4 crumbsGradient(float3 x)
{
    int3 k = int3(floor(x));
    float3 f = frac(x);
    float3 t = f * f * (3. - 2. * f);
    uint seed = uint(dot(k, int3(1, 1973, 109031)));
    float4 a = float4(random01(seed), random01(seed + 1973), random01(seed + 109031), random01(seed + 111004));
    float4 b = float4(random01(seed + 1), random01(seed + 1974), random01(seed + 109032), random01(seed + 111005));
    float4 y = lerp(a, b, t.x);
    float2 z = lerp(y.xz, y.yw, t.y);
    float4 dx = b - a;
    float3 g = float3(lerp(lerp(dx.x, dx.y, t.y), lerp(dx.z, dx.w, t.y), t.z),
                      lerp(y.y - y.x, y.w - y.z, t.z), z.y - z.x);
    return float4(12. * f * (1. - f) * g, 2. * lerp(z.x, z.y, t.z) - 1.);
}

float crumbs(float3 x)
{
    return crumbsGradient(x).w;
}

// A compact, rounded grain with an analytic slope. Offset the centres
// inside the lattice and keep each radius below the cell boundary, so
// the same eight neighbours suffice on a vertical wall and on a floor.
float4 aggregates(float3 q)
{
    int3 cell = int3(floor(q));
    float3 f = frac(q);
    float4 grains = 0.;
    [unroll] for (int i = 0; i < 8; ++i)
    {
        int3 corner = int3(i & 1, (i >> 1) & 1, i >> 2);
        uint s = scramble(uint(dot(cell + corner, int3(1, 1973, 109031))));
        float3 offset = (float3(uint3(s, s >> 8, s >> 16) & 255u) / 255. - .5) * .46;
        float size = .29 + .47 * (float(s >> 24) / 255.);
        float3 d = (f - float3(corner) - offset) / size;
        float a = saturate(1. - dot(d, d));
        grains += float4(-2. * d * a * (4. - 3. * a), size * a * a * (2. - a));
    }
    return grains;
}

float clinging(float4 mark)
{
    float broken = smoothstep(.0008, .017, abs(mark.r) + mark.b * .009);
    float soft = 1. - smoothstep(.75, .90, mark.g);
    return broken * max(soft, .64 * smoothstep(.087, .162, -mark.r));
}

static const float3x3 tiltCrust = float3x3(.36, .48, .8, -.8, .60, 0., -.48, -.64, .60);
float4 tufts(float3 q)
{
    float4 g = aggregates(mul(tiltCrust, q) * 11.63 + 13.17);
    return float4(mul(g.xyz, tiltCrust), g.w);
}

float2 turn(float2 p)
{
    return float2(.8 * p.x + .6 * p.y, .8 * p.y - .6 * p.x);
}

// The loose fringe and the solid centre sample the same patch of snow.
float bankSlip(float2 p)
{
    float vein = noise(turn(p) * 3.78 + 5.3) + .47 * noise(p * 9.82 + 7.4);
    return smoothstep(-.86, .73, vein);
}

float fbm(float2 p)
{
    return noise(p) * .61 + noise(turn(p) * 2.12 + 9) * .27 + noise(p * 4.29 + 3) * .12;
}

float farBorder(float2 p)
{
    return smoothstep(FIELD_SIZE * .5 - .55, FIELD_SIZE * .5 - .02, maxAbs(p));
}

float2 nearUV(float2 p)
{
    return p / FIELD_SIZE + .5;
}

float untouched(float2 p)
{
    float border = farBorder(p);
    float h = lerp(baseFine.SampleLevel(linearClamp, nearUV(p), 0),
                   baseWide.SampleLevel(linearClamp, p / LAND_SIZE + .5, 0), border);
    return h * lerp(layerAt(DRIFTS, p), 1, smoothstep(9., 19., length(p)));
}

float4 memoryAt(float2 p)
{
    return tracks.SampleLevel(linearClamp, nearUV(p), 0) * ((1 - farBorder(p)) * layerAt(DEFORM, p));
}

float height(float2 p)
{
    return untouched(p) + memoryAt(p).x;
}

// Roll one broken layer out over the exposed face and recess the
// softer snow just beneath it. The ground, glints and ice plates use
// the same map. XY is the horizontal offset, ZW its local height slope.
float4 ledge(float2 p)
{
    float4 mark = memoryAt(p);
    float amount = mark.a * smoothstep(.015, -.049, mark.r) * smoothstep(-.354, -.253, mark.r);
    amount *= smoothstep(5.3, 1.52, length(p - eye().xz));
    if (amount < .001)
        return 0.;
    const float2 tap = float2(.086, 0.);
    float4 h = float4(memoryAt(p - tap).x, memoryAt(p + tap).x,
                      memoryAt(p - tap.yx).x, memoryAt(p + tap.yx).x);
    float2 down = h.xz - h.yw;
    float slope = length(down);
    float depth = -min(min(h.x, h.y), min(h.z, h.w));
    amount *= smoothstep(.173, .318, depth) * smoothstep(.14, .267, slope);
    float block = noise(turn(p) * 5.34 + 132.) + .42 * noise(p * 10.74 + 7.6);
    float patch = smoothstep(-.56, .42, block + .26 - .51 * bankSlip(p));
    float seam = .103 + .061 * noise(p * 3.37 + 8.86) + .018 * block;
    float2 width = float2(.047, .058);
    float2 y = (mark.r + seam + float2(0., .078)) / width;
    float2 wave = float2(.029, -.009) * exp(-y * y);
    float2 axis = down * (amount * patch / max(.0001, slope));
    return float4(axis * (wave.x + wave.y), axis * dot(wave, -2. * y / width));
}

// Additional relief below the displacement texel. Keep it in world space so
// the same crust supports the ground mesh and the plates resting on top.
float crustHeight(float2 p)
{
    float4 mark = memoryAt(p);
    float h = untouched(p) + mark.x;
#ifdef SNOW_SURFACE
    // Millimetre-scale relief from the two metre Snow 02 material. Keep the
    // top of the ice and the geometry used by glints in exact agreement.
    float2 patch = p * .50;
    float lod = clamp(log2(field.z * 1024) - stampInfo.y, 0., 4.);
    float broad = snowRelief.SampleLevel(anisoWrap, patch, lod) - .559;
    float broken = snowRelief.SampleLevel(anisoWrap, turn(p) * .287 + 3.17, lod) - .559;
    h += layerAt(GRAIN, p) * smoothstep(19., 7., length(p - eye().xz)) * (1 - .79 * mark.y)
         * (.0078 * broad + .0090 * broken) * (1 + 1.1 * saturate(mark.b + abs(mark.x) * 7));
#endif
    float closeup = smoothstep(1.37, .43, length(float3(p.x, h, p.y) - eye())) * layer(GRAIN);
    if (closeup > .001 && stampInfo.y > 0)
    {
        float churn = saturate(abs(mark.x) * 9 + mark.b) * (1 - .59 * mark.y);
        float lumps = fbm(p * 51 + float2(7, 146));
        float ridges = noise(p * 227) * .00087 + noise(turn(p) * 409) * .00058;
        float crystals = smoothstep(.15, .83, noise(p * 148 + 4.8)) * smoothstep(-.61, .3, lumps);
        h += closeup * (churn * (lumps * .0115 + crystals * .0044) + ridges * (1 + churn * .63));
    }
    return h;
}

float3 crustNormal(float2 p)
{
    float2 dx = float2(field.z * .178, 0);
    return normalize(
        float3(crustHeight(p - dx) - crustHeight(p + dx), 2 * dx.x, crustHeight(p - dx.yx) - crustHeight(p + dx.yx)));
}

float3 surfaceNormal(float2 p, float dx, out float meanHeight)
{
    float2 x = float2(dx, 0), z = x.yx;
    float4 h = float4(height(p - x), height(p + x), height(p - z), height(p + z));
    meanHeight = dot(h, .25);
    return normalize(float3(h.x - h.y, 2 * dx, h.z - h.w));
}

float3 surfaceNormal(float2 p, float dx)
{
    float meanHeight;
    return surfaceNormal(p, dx, meanHeight);
}

float3 lightCoord(float3 p)
{
    float3 q = mul(lightMatrix, float4(p, 1)).xyz;
    return float3(q.xy * float2(.5, -.5) + .5, q.z);
}

float treeShadow(float3 p, float spread)
{
    float3 q = lightCoord(p);
    if (any(abs(q.xy - .5) > .49))
        return 1;
    float test = 0;
    [unroll] for (int i = 0; i < 8; i++)
    {
        float a = i * 2.39996323;
        float2 offset = float2(cos(a), sin(a)) * sqrt((i + .5) / 8.) * float2(.02381, .03846) * spread;
        test += smoothstep(-.00025, .00025, q.z - spruceDepth.SampleLevel(linearClamp, q.xy + offset, 0) + .00031);
    }
    return test * .125;
}
#ifdef TREE_CASCADE
// A second, static orthographic cascade for self-shadowing and tree lines.
// Restrict the outer map to the valley, keeping the near field unobstructed.
Texture2D<float> forestDepth : register(t6);

float3 outerCoord(float3 p)
{
    float3 q = mul(lightMatrix, float4(p, 1)).xyz;
    q.xy *= float2(42., 26.) / 135.;
    q.z = .5 + (q.z - .5) * .49;
    return q;
}

float outerLight(float3 p)
{
    float3 q = outerCoord(p);
    q.xy = q.xy * float2(.5, -.5) + .5;
    float sum = 0;
    [unroll] for (int i = 0; i < 6; ++i)
    {
        float a = i * 2.39996323;
        float z = forestDepth.SampleLevel(linearClamp, q.xy + float2(cos(a), sin(a)) * (.000125 * sqrt(float(i))), 0);
        sum += smoothstep(-.00024, .00024, q.z - z + .00023);
    }
    return sum / 6.;
}
#endif
float3 turnBall(float3 n)
{
    return n + 2 * cross(spin.xyz, cross(spin.xyz, n) + spin.w * n);
}

float2 ballUV(float3 n)
{
    return float2(.5 + atan2(n.x, n.z) / TAU, acos(clamp(n.y, -1., 1.)) / PI_S);
}

float pastBall(float3 p)
{
    float3 delta = ball.xyz - p;
    float along = dot(delta, sun());
    float r = ball.w;
    float soft = .012 + max(0., along) * .019;
    return along < 0 ? 1 : smoothstep(r - soft, r + soft, length(delta - along * sun()));
}

float3 mist(float3 c, float3 p)
{
    float3 v = p - eye();
    float d = length(v);
    float mu = saturate(dot(v / d, sun()));
    float forward = pow(mu, 7.);
    float softSun = (1 - skyLight.a) * (1 - sunlight.a) * smoothstep(.44, .09, sun().y);
    float distant = smoothstep(12, 65, d);
    float3 fog = lerp(ambient() * .83, horizon.rgb, distant);
    fog += sunColor() * (.012 + .036 * forward + .19 * distant) * forward;
    // Low winter light is scattered most strongly through the distant
    // trees, where there is a long path through ice and suspended snow.
    float valley = smoothstep(4., 25., d) * softSun;
    fog += sunColor() * valley * (.036 + .081 * forward + .092 * pow(mu, 38.));
    float strength = horizon.a * (1.68 + .41 * valley - .73 * smoothstep(25, 105, d));
    return lerp(c, fog, 1 - exp(-max(0., d - 3) * strength * (.68 + forward * .74)));
}

struct Screen
{
    float4 pos : SV_POSITION;
    float2 uv : TEXCOORD0;
};

Screen screenVS(uint id : SV_VertexID)
{
    Screen o;
    o.uv = float2((id << 1) & 2, id & 2);
    o.pos = float4(o.uv * float2(2, -2) + float2(-1, 1), .0000006, 1);
    return o;
}
#endif
