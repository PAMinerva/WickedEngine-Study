#define SNOW_SURFACE
#include "common.hlsli"

StructuredBuffer<SnowParticle> motes : register(t6);

struct Sprite
{
    float4 clip : SV_Position;
    float2 uv : TEXCOORD0;
    float4 color : COLOR0;
    float3 data : TEXCOORD1;
    float2 clump : TEXCOORD2;
};

float2 corner(uint id)
{
    const float2 corners[6] = {float2(-1, -1), float2(1, -1), float2(1, 1),
                               float2(-1, -1), float2(1, 1),  float2(-1, 1)};
    return corners[id];
}

Sprite hidden()
{
    Sprite o = (Sprite)0;
    o.clip = float4(0, 0, -1, 1);
    return o;
}

float bokeh(float z)
{
    return abs(1. - z / lens.x) * lens.y * viewport.y / max(.02, z);
}

// Integrate only the part of the powder volume between the camera and
// this fragment. Evaluate at the centre once per vertex for soft edges.
float transmissionTo(float3 p)
{
    if (airShift.w <= 0 || layer(POWDER) < .001)
        return 1;
    float3 delta = p - eye();
    float3 direction = sign(delta) / max(1.e-6, abs(delta));
    float3 box = airSize * airOrigin.w;
    float3 a = (airOrigin.xyz - eye()) * direction;
    float3 b = (airOrigin.xyz + box - eye()) * direction;
    float3 nearT = min(a, b), farT = max(a, b);
    float start = max(0., max(max(nearT.x, nearT.y), nearT.z));
    float end = min(1., min(min(farT.x, farT.y), farT.z));
    if (end <= start)
        return 1;
    float3 local = (eye() + delta * start - airOrigin.xyz) / box;
    float stride = (end - start) / 16.;
    float3 stepV = delta * stride / box;
    float extinction = 0;
    [unroll] for (int k = 0; k < 16; k++) extinction += vapor.SampleLevel(linearClamp, local + stepV * (k + .5), 0).w;
    return exp(-extinction * length(delta) * stride * 6.86 * layer(POWDER));
}

Sprite quad(uint id, float3 p, float size, float2 streak, float4 color, float kind, float seed)
{
    float4 clipPos = project(p);
    if (clipPos.w < .04 || any(abs(clipPos.xy) > clipPos.w * 1.35))
        return hidden();
    Sprite o;
    float2 uv = corner(id);
    float pixels = viewport.y / (2 * upTan.w * clipPos.w);
    float r = max(.52, pixels * size);
    float blur = bokeh(clipPos.w);
    // A snowflake close to the glass spreads over a soft disk.
    // Keep detail and motion streaks on flakes near the focal plane.
    float soft = kind == 3 ? smoothstep(.0012, .0076, blur * viewport.w) : 0.;
    float radius = sqrt(r * r + blur * blur * lerp(.26, 1.65, soft));
    float2 axis = streak * pixels * (1. - .67 * soft) + float2(1e-5, 0);
    float2 dir = normalize(axis);
    float2 offset = dir * uv.x * (radius + length(axis)) + float2(-dir.y, dir.x) * uv.y * radius;
    clipPos.xy += offset * 2 * viewport.zw * clipPos.w;
    o.clip = clipPos;
    o.uv = uv;
    o.color = color;
    o.color.w *= min(1., pow(r / radius, 1.35));
    o.color.w *= transmissionTo(p);
    o.data = float3(clipPos.w, kind, seed);
    o.clump = float2(soft, 0);
    return o;
}

float2 velocity2(float3 v)
{
    return float2(dot(v, rightTan.xyz), dot(v, upTan.xyz));
}

float3 iceLight(float3 p, float seed)
{
    float high = pow(saturate(dot(normalize(p - eye()), sun())), 5);
    float shadow = pastBall(p) * treeShadow(p, .078);
    return ambient() * (1.16 + seed) + sunColor() * (.091 + .37 * seed + .225 * high) * (.18 + .82 * shadow);
}

Sprite dustVS(uint id : SV_VertexID, uint k : SV_InstanceID)
{
    SnowParticle a = motes[k];
    if (a.age < 0 || layer(POWDER) < .001)
        return hidden();
    float t = a.age / a.life;
    bool mist = a.type == 2;
    bool tree = a.source != PARTICLE_GROUND;
    float fade = (1 - smoothstep(.43, 1, t)) * layer(POWDER);
    float size = a.size * (mist ? .58 + 2 * t : (a.type == 1 && !tree ? 1.21 : 1.));
    float opacity = mist ? (tree ? (a.source == PARTICLE_TWIG ? .161 : .127) : .009) : .75;
    float3 c = iceLight(a.pos, a.seed);
    if (tree)
    {
        if (a.type == 1)
            opacity = .93;
        c = lerp(c, ambient() * 1.9 + sunColor() * .085, .55);
    }
    Sprite o =
        quad(id, a.pos, size, mist ? 0 : velocity2(a.velocity) * .0023, float4(c, fade * opacity),
             tree && a.type == 1 ? 4 : a.type, a.seed);
    if (a.type == 1)
        o.clump = float2(a.age * (2.5 + 13.8 * a.seed) + a.seed * 33, pastBall(a.pos) * treeShadow(a.pos, .062));
    return o;
}

Sprite snowVS(uint id : SV_VertexID, uint k : SV_InstanceID)
{
    // Two periodic world volumes: sparse clumps close to the camera and a
    // broader field of smaller ice. Fade *before* a cell wraps on any axis.
    float3 r = rand3(581u * k);
    bool nearField = (k % 13) == 0;
    float3 span = nearField ? float3(10, 6, 10) : float3(24, 12, 24);
    float size = .00085 + .0049 * pow(r.x, 3.8);
    float heavy = smoothstep(.22, .96, weather.y);
    if (nearField)
        size *= 1.91 + .23 * heavy;
    else
        size *= 1.13 + .21 * heavy;
    float speed = .31 + r.z * .84 + size * 41;
    float flutter = clockTime() * (.73 + r.z * 1.17) + r.y * 25;
    float t = clockTime(), drift = weather.z;
    float3 p = rand3(k * 4831u) * span;
    float2 sway = float2(.34, .24) * sin(t * float2(.81, 1.17) + r.xy * 28.);
    sway += float2(.056, .026) * cos(float2(2.4, 2.93) * flutter);
    p.xz += windAxis * (drift * (.63 + r.y * .32)) + sway;
    p.y -= t * speed + .032 * sin(1.7 * flutter);
    float3 cell = frac((p - eye()) / span + .5) - .5;
    p = cell * span + eye();
    float4 projected = project(p);
    if (projected.w < .18 || any(abs(projected.xy) > projected.w * 1.1) || p.y < height(p.xz))
        return hidden();
    float fade = smoothstep(.19, .62, projected.w) * smoothstep(.495, .388, max(maxAbs(cell.xz), abs(cell.y)));
    float3 v = float3(windAxis.x * weather.x, -speed, windAxis.y * weather.x);
    float3 c = iceLight(p, r.y) * (.99 + .58 * heavy);
    float alpha = fade * (.54 + .34 * r.z) * layer(FLAKES) * (.84 + .16 * sin(flutter * 5.7));
    return quad(id, p, size, velocity2(v) * .0034, float4(c, alpha), 3, r.y);
}

Sprite streamVS(uint id : SV_VertexID, uint k : SV_InstanceID)
{
    float3 seed = rand3(k * 1861);
    float2 p = rand2(k * 2523) * 16 + windAxis * (weather.z * (.44 + .56 * seed.x));
    p = frac((p - eye().xz) / 16 + .5) * 16 + eye().xz - 8;
    float gust =
        smoothstep(.03, .78, noise(float2(dot(p, windAxis) * .47 - .43 * clockTime(), dot(p, float2(.37, .93)) * 2.2)));
    if (gust < .04)
        return hidden();
    float lift = .018 + .32 * seed.z * seed.z * abs(sin(clockTime() * 2.2 + seed.x * 26)) * gust;
    float crest = max(height(p), height(p - windAxis * .21) - .035);
    float3 pos = float3(p.x, crest + lift, p.y);
    float3 v = float3(windAxis.x, 0, windAxis.y) * weather.x;
    float alpha = layer(STREAM) * smoothstep(.65, 3, weather.x) * gust * .47;
    return quad(id, pos, .0013 + seed.x * .0022, velocity2(v) * .0026, float4(iceLight(pos, seed.y), alpha), 3, seed.y);
}

float4 flakePS(Sprite i) : SV_Target
{
    float r = dot(i.uv, i.uv);
    clip(1 - r);
    float gap = sceneZ(i.clip.xy * viewport.zw) - i.data.x;
    clip(gap + .002);
    float opacity = 1 - smoothstep(.35, 1, r + .14 * noise(i.uv * 3.9 + 23 * i.data.z));
    if (abs(i.data.y - 2) < .25)
    {
        float cloud = fbm(i.uv * 3.2 + i.data.z * 21);
        opacity = pow(saturate(1 - r + .34 * cloud), 2.) * smoothstep(0, .12, gap);
    }
    else
    {
        opacity *= smoothstep(-.002, .016, gap);
        if (abs(i.data.y - 3) < .25)
        {
            float aggregate = noise(i.uv * 4.9 + i.data.z * 21) * .36 + noise(i.uv * 11.8) * .16;
            float inFocus = opacity * (.83 - .19 * aggregate) * (1 - smoothstep(.5, .99, r + aggregate));
            float disk = .58 * (1. - smoothstep(.15, .95, r)) * smoothstep(0., .06, gap);
            opacity = lerp(inFocus, disk, i.clump.x);
        }
        bool falling = i.data.y > 3.5;
        if (falling || abs(i.data.y - 1) < .25)
        {
            // Tumble a compact, frosted clod. Use a hemisphere normal in
            // camera space for the near ones, with a soft granular boundary.
            float a = i.clump.x;
            float2 uv = i.uv * cos(a) + float2(-i.uv.y, i.uv.x) * sin(a);
            uv.y *= 1.13 + .44 * i.data.z;
            if (falling)
            {
                // Compact cores break along the axes of the twig. Keep the
                // uneven silhouette attached as each piece tumbles.
                uv += float2(noise(uv * 2.45 + i.data.z * 25), noise(uv.yx * 3.9 - i.data.z * 29)) * .286;
                uv.y *= .934 + .252 * i.data.z;
            }
            float pit = fbm(uv * 4.8 + i.data.z * 53);
            float dist = dot(uv, uv) + .51 * pit + .19 * noise(uv * 12);
            opacity *= 1 - smoothstep(.57, 1, dist);
            float3 n = normalize(rightTan.xyz * i.uv.x + upTan.xyz * i.uv.y - forwardDt.xyz * sqrt(saturate(1 - dist)));
            float exposed = saturate(dot(n, sun()) * .82 + .32);
            float3 lit = ambient() * (1.12 + .48 * n.y) + sunColor() * i.clump.y * (.044 + .52 * exposed);
            float edge = pow(saturate(dist), 1.8);
            float through = pow(saturate(dot(normalize(ray(i.clip.xy * viewport.zw)), sun())), 4);
            lit += sunColor() * i.clump.y * through * (.052 + .129 * edge);
            if (falling)
            {
                // In the canopy the top faces see filtered skylight. Keep
                // the darkening on the clod itself, outside its powder wake.
                float flank = noise(uv * 7.4 + i.data.z * 17);
                float soft = saturate(.47 + .63 * n.y + .41 * pit);
                lit = ambient() * (.42 + .79 * soft + .24 * flank)
                    + sunColor() * i.clump.y * (.032 + exposed * .56 + through * (.054 + .103 * edge));
            }
            i.color.rgb = lit * (.9 + .25 * pit);
        }
    }
    return float4(i.color.rgb, i.color.a * opacity);
}

// A hierarchy of stable crystal sites. Changes in V select different facets,
// rather than changing the seed with time or dragging noise along with the eye.
Sprite glintVS(uint id : SV_VertexID, uint k : SV_InstanceID)
{
    uint level = k / 65536;
    float stepSize = .0049 * exp2(level);
    int2 cell = int2(k & 255, (k >> 8) & 255) - 128 + int2(floor(eye().xz / stepSize));
    uint seed = id2(cell) ^ scramble(level + 8);
    float2 p = (cell + rand2(seed)) * stepSize;
    float d = maxAbs(p - eye().xz) / (128 * stepSize);
    float edge = smoothstep(1, .79, d) * (level == 0 ? 1 : smoothstep(.39, .5, d));
    if (edge < .001)
        return hidden();
    float3 pos = float3(p.x, crustHeight(p) + .0035, p.y);
    pos.xz += ledge(p).xy;
    float4 cp = project(pos);
    if (cp.w < .046 || any(abs(cp.xy) > cp.w * 1.1))
        return hidden();
    float3 v = normalize(eye() - pos);
    float3 h = normalize(v + sun());
    float3 r = rand3(seed + 1777);
    float3 facet = normalize(float3(r.x - .5, .49, r.y - .5));
    float strength = smoothstep(.9895, 1, dot(facet, h)) * edge;
    if (strength < .03)
        return hidden();
    float4 cache = lighting.SampleLevel(linearClamp, nearUV(p), 0);
    float lit = cache.x * cache.a * pastBall(pos);
    float bright = (.082 + .918 * lit) * (1 - skyLight.a * .92) * layerAt(GLINTS, p);
    float3 color = lerp(ambient() * 6.4, sunColor(), lit) * (.86 + .155 * cos(6.28 * r.z + float3(0, 2.1, 4.2)));
    float pixels = clamp((.57 + r.z * .99 + .34 / max(.7, cp.w)) * sqrt(viewport.y / 900.), .72, 2.71);
    float blur = min(36., bokeh(cp.w));
    float radius = pixels + blur * .39;
    Sprite o;
    o.uv = corner(id);
    o.clip = cp;
    o.clip.xy += o.uv * radius * viewport.zw * 2 * cp.w;
    o.color = float4(color * strength * bright * (1.6 + 4.2 * r.z) * min(1., square(pixels / radius) * 2.7), 1);
    o.data = float3(cp.w, blur / radius, r.z);
    o.clump = 0;
    return o;
}

float4 glintPS(Sprite i) : SV_Target
{
    clip(sceneZ(i.clip.xy * viewport.zw) - i.data.x + .006);
    float r = dot(i.uv, i.uv);
    float w = lerp(exp(-r * 4.45), smoothstep(1., .58, r), saturate(i.data.y));
    return float4(i.color.rgb * w, 1);
}

// In the macro view the uppermost ice plates have real edges and parallax.
struct Plate
{
    float4 clip : SV_Position;
    float4 c : COLOR0;
    float2 uv : TEXCOORD0;
};

Plate iceVS(uint id : SV_VertexID, uint k : SV_InstanceID)
{
    int2 cell = int2(k % 352, k / 352) + int2(round(focus.xy / .00115)) - 176;
    uint seed = id2(cell);
    float3 r = rand3(seed);
    float2 p = (cell + rand2(seed + 987)) * .00115;
    float3 centre = float3(p.x, crustHeight(p) + .00045, p.y);
    centre.xz += ledge(p).xy;
    float3 base = surfaceNormal(p, .005);
    float3 n = normalize(base * lerp(.066, 1.3, random01(seed + 64)) + float3(r.x - .5, .04, r.z - .5) * 2.65);
    float3 x = normalize(cross(n, float3(0, 0, 1))), z = cross(x, n);
    float kind = random01(seed + 2184);
    // Flat hexagonal plates, six-armed dendrites, and slender needles.
    uint cornerIndex = id % 3;
    float a = (id / 3 + min(1u, cornerIndex)) * 1.04719755 + TAU * r.x;
    float2 uv = cornerIndex == 2 ? 0. : float2(sin(a), cos(a));
    float size = (.00028 + .00062 * r.y) * layerAt(GRAIN, p);
    if (kind > .45)
    {
        a = (id / 3) * 1.04719755 + TAU * r.x;
        float2 axis = float2(sin(a), cos(a));
        uv = cornerIndex == 2 ? axis * 1.59 : axis * -.18 + float2(-axis.y, axis.x) * (cornerIndex == 0 ? -.072 : .072);
        if (kind > .77)
            uv *= float2(.29, 1.7);
    }
    float3 pos = centre + (x * uv.x + z * uv.y) * size;
    float4 cache = lighting.SampleLevel(linearClamp, nearUV(p), 0);
    float3 v = normalize(eye() - centre);
    float fresnel = pow(1 - saturate(dot(n, v)), 4);
    float shine = pow(saturate(dot(reflect(-sun(), n), v)), 165.);
    float lit = cache.r * cache.a;
    float3 baseLight = ambient() * (.61 + .56 * r.z + fresnel * .72);
    float satLight = cache.g * cache.a * .61 + lit * (.04 + .154 * abs(dot(n, sun())));
    float forward = pow(saturate(dot(-v, sun())), 8.0);
    float transmit = pow(saturate(dot(n, normalize(sun() - v))), 9.0);
    satLight += lit * forward * transmit * .37;
    Plate o;
    o.clip = project(pos);
    o.uv = uv;
    o.c.rgb = baseLight + sunColor() * (satLight + lit * shine * layer(GLINTS) * 4.4);
    o.c.a = .24 + .37 * r.z + fresnel * .29;
    return o;
}

float4 icePS(Plate i) : SV_Target
{
    float radial = length(i.uv);
    float facet = .5 + .5 * cos(6 * atan2(i.uv.y, i.uv.x));
    float rim = smoothstep(.62, .85, radial);
    float etching = smoothstep(.83, 1., facet) * (1 - rim);
    return float4(i.c.rgb * (.7 + rim * .59 + .45 * etching), i.c.a * (.81 + .19 * rim));
}
