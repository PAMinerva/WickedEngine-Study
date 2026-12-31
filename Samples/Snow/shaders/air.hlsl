#include "common.hlsli"

// Semi-Lagrangian velocity and density, on a moving world-space grid. All
// quantities except voxel indices are in metres, seconds and metres/second.
RWTexture3D<float4> newAir : register(u0);
RWTexture3D<float> scalar : register(u1);
Texture3D<float4> divergenceField : register(t11);
Texture3D<float> pressureField : register(t12);
StructuredBuffer<SnowParticle> motes : register(t6);
[[vk::image_format("r32ui")]] RWTexture3D<uint> spray : register(u2);
Texture3D<uint> trails : register(t13);
Texture2D<float4> surfaceFlow : register(t7);

float4 advected(float3 uv)
{
    if (any(abs(uv - .5) > .5))
        return 0;
    return vapor.SampleLevel(linearClamp, uv, 0);
}

[numthreads(4,4,4)]
void advectCS(uint3 id : SV_DispatchThreadID)
{
    float3 old = (id + .5 + airShift.xyz) / airSize;
    float3 scale = min(dt(), .0417) / (airOrigin.w * airSize);
    float4 last = advected(old);
    float3 halfway = advected(old - .5 * scale * last.xyz).xyz;
    newAir[id] = advected(old - scale * halfway);
    spray[id] = 0;
    int3 previous = int3(id) + int3(round(airShift.xyz));
    scalar[id] = any(previous < 0) || any(previous >= int3(airSize))
                     ? 0
                     : .82 * pressureField.Load(int4(clamp(previous, 0, int3(airSize) - 1), 0));
}

// A moving clod entrains air and loses a fine mist along its actual arc.
// Rasterize the swept capsule, not just its end, even at low frame rates.
// An atomic maximum keeps the strongest wake in a crowded voxel and its
// velocity together. Overlapping clods cannot produce runaway opacity.
[numthreads(64,1,1)]
void depositCS(uint3 id : SV_DispatchThreadID)
{
    if (id.x >= uint(wake.w))
        return;
    SnowParticle a = motes[id.x];
    if (a.age < 0 || a.type != 1 || a.size < .0039)
        return;
    float speed = length(a.velocity);
    float amount = saturate(speed * .31) * smoothstep(.0039, .0135, a.size);
    amount *= (1 - smoothstep(.22, .91, a.age / a.life)) * (.45 + .55 * a.seed);
    if (amount < .015)
        return;
    float3 end = (a.pos - airOrigin.xyz) / airOrigin.w - .5;
    float activeTime = a.source == PARTICLE_GROUND ? dt() : min(dt(), a.age);
    float3 stepV = a.velocity * (min(activeTime, .05) / airOrigin.w);
    float rad = 1.11 + saturate(a.size / .015) * 1.24;
    // Snow breaking off close to the camera entrains a wider plume
    // than the fine spray from shoes, without adding a separate emitter.
    if (a.source == PARTICLE_TWIG)
    {
        rad += 2.36 * smoothstep(.005, .045, a.size);
        amount = saturate(amount * 1.55);
    }
    int3 lo = max(0, int3(ceil(min(end, end - stepV) - rad)));
    int3 hi = min(int3(airSize) - 1, int3(floor(max(end, end - stepV) + rad)));
    if (any(lo > hi))
        return;
    uint3 vel = uint3(round(saturate(.5 + a.velocity / 16.) * 255));
    uint encoded = vel.x | (vel.y << 8) | (vel.z << 16);
    for (int z = lo.z; z <= hi.z; z++)
        for (int y = lo.y; y <= hi.y; y++)
            for (int x = lo.x; x <= hi.x; x++)
            {
                int3 q = int3(x, y, z);
                float3 delta = end - float3(q);
                delta -= stepV * saturate(dot(delta, stepV) / max(.0001, dot(stepV, stepV)));
                float weight = amount * square(saturate(1. - dot(delta, delta) / square(rad)));
                uint packed = uint(round(weight * 255));
                if (packed > 0)
                    InterlockedMax(spray[q], (packed << 24) | encoded);
            }
}

[numthreads(4,4,4)]
void flowCS(uint3 id : SV_DispatchThreadID)
{
    float cell = airOrigin.w;
    float3 p = airOrigin.xyz + (id + .5) * cell;
    float3 old = (id + .5 + airShift.xyz) / airSize;
    float4 last = advected(old);
    float stepSize = min(dt(), .0417);
    float4 air = divergenceField[id];
    // Reverse the provisional step in the new frame. Bound the correction
    // by the old interpolation cell to keep density positive and avoid halos.
    if (last.w > .0001 || air.w > .0001)
    {
        float3 travel = stepSize * last.xyz / (cell * airSize);
        float4 back = divergenceField.SampleLevel(linearClamp, (id + .5) / airSize + travel, 0);
        float3 midway = advected(old - .5 * travel).xyz;
        int3 corner = floor(old * airSize - .5 - (stepSize / cell) * midway);
        float4 low = air, high = air;
        [unroll] for (int k = 0; k < 8; ++k)
        {
            int3 c = corner + int3(k & 1, (k >> 1) & 1, (k >> 2) & 1);
            float4 value = vapor.Load(int4(clamp(c, 0, int3(airSize) - 1), 0));
            low = min(low, value);
            high = max(high, value);
        }
        air = clamp(air + float4(.28, .28, .28, .465) * (last - back), low, high);
    }
    if (focus.w > .5)
        air = 0;
    float speed = length(wake.xz);
    float3 wind = float3(windAxis.x, 0, windAxis.y) * weather.x * .36;
    float3 relative = p - ball.xyz;
    float3 fwd = float3(wake.x, 0, wake.z) / max(speed, .01);
    float3 side = float3(-fwd.z, 0, fwd.x);
    float h = height(p.xz);
    float above = p.y - h;
    float lateral = dot(relative, side);
    float churn = saturate(.46 + .75 * fbm(p.xz * 3.16 + sign(lateral) * 8));
    float tuft = smoothstep(.22, .73, churn);
    float along = dot(relative, fwd);
    float plume =
        exp(-square((abs(lateral) - .243) / .125) - square((along - .055) / .187) - square((above - .072) / .118))
        * saturate(speed * .355);
    float landing = exp(-square((length(relative.xz) - .259) / .119) - square(above / .205)) * saturate(wake.y * .22)
                    * (1 - incoming.w * .87);
    float amount = saturate(plume * (.27 + 2.01 * tuft) + landing) * layer(POWDER);
    float3 target = fwd * speed * (.21 + .34 * tuft) + side * sign(lateral) * (1.53 + 2.25 * churn)
                    + float3(0, 1.12 + 3.19 * tuft, 0);
    target += landing * float3(relative.x * 5, 2.22, relative.z * 5);
    // A plunging sphere expels snow over an expanding rim for the duration
    // of compression. Uneven release around the rim forms individual jets.
    if (incoming.w > .001 && impact.w < .167)
    {
        float2 delta = p.xz - impact.xz;
        float radius = length(delta);
        float2 radial = delta / max(.001, radius);
        float lobe = saturate(.51 + .96 * noise(radial * 4.64) + .52 * noise(radial * 10.8));
        float r = .232 + .069 * lobe + .73 * impact.w;
        float annulus = exp(-square((radius - r) / .126) - square((above - .062) / .159));
        float kick = annulus * (1 - smoothstep(.04, .167, impact.w)) * incoming.w;
        float jet = kick * (.115 + 1.34 * square(lobe)) * layer(POWDER);
        float3 eject = float3(radial.x, .171 + 1.17 * square(lobe), radial.y) * (2.68 + 1.39 * lobe);
        eject.xz += float2(radial.y, -radial.x) * noise(radial * 6.9) * .97;
        eject += float3(incoming.x, 0, incoming.z) * .35;
        target = lerp(target, eject, saturate(jet / (jet + amount + .0001)));
        amount += jet * .277;
    }
    // Each heel strike lasts more than one simulation step. A compressing
    // sole displaces powder at its perimeter, with a bias toward the toe.
    [unroll] for (int k = 0; k < 4; k++)
    {
        if (bootSource[k].w <= 0)
            continue;
        float3 delta = p - bootSource[k].xyz;
        if (any(abs(delta) > .42))
            continue;
        float2 heading = bootMotion[k].xz;
        float2 outer = float2(heading.y, -heading.x);
        float2 footprint = float2(dot(delta.xz, outer), dot(delta.xz, heading));
        float age = bootMotion[k].w;
        float kick = bootSource[k].w;
        float2 dir = outer * footprint.x + heading * (footprint.y - clamp(footprint.y, -.086, .092));
        float around = length(dir);
        float3 sideways = float3(dir.x, 0, dir.y) / max(around, .015);
        float burst = exp(-square((around - .076 - age * .45) / .060) - square((above - .035) / .082));
        float jet = burst * (1 - smoothstep(.03, .135, age)) * kick * (.54 + .82 * tuft) * layer(POWDER);
        // A low spray follows a normal step. Reserve a taller, denser
        // puff for a hard landing. Most loose snow stays on the bank.
        float landingBoost = smoothstep(1.1, 1.68, kick);
        float3 impulse =
            sideways * (1.39 + churn) + float3(0, .73 + .71 * tuft + .71 * landingBoost, 0) + bootMotion[k].xyz * .78;
        target = lerp(target, impulse * kick, saturate(jet / (jet + amount + .0001)));
        amount += jet * (.173 - .052 * mantle.z + .147 * landingBoost);
    }
    // The leg parts the loose top layer well above the sole. The denser
    // lobe follows the leading shin. Carry it forwards, then let the same
    // air solver that handles impacts and wind disperse it in world space.
    if (wading.z > .08 && maxAbs(p.xz - walker.xz) < .57 && above > -.036)
    {
        float2 right = float2(wading.y, -wading.x);
        float2 across = p.xz - walker.xz;
        float x = dot(across, right);
        float z = dot(across, wading.xy);
        float top = p.y - untouched(p.xz);
        float drive = smoothstep(.08, .93, wading.z) + .57 * smoothstep(1., 2.52, wading.z);
        float lead = wading.w;
        float arc = z - .234 + 1.38 * square(x);
        float heel = exp(-square((x - .183 * lead) / .112));
        float jet = exp(-square((arc - .055 * abs(lead)) / .147) - square((top - .009) / .103));
        jet *= smoothstep(.374, .151, abs(x)) * smoothstep(-.18, -.07, z);
        jet *= (.21 + .94 * heel) * (.31 + .75 * abs(lead)) * (.56 + .75 * tuft);
        // A short, lower wake leaves the heel as the other shin splits the
        // bank. Both sources stop with fresh contact, even during a turn.
        float trail = exp(-square((x + .124 * lead) / .123)
                        - square((z + .142 + .046 * abs(lead)) / .119)
                        - square((top + .029) / .122));
        trail *= (.37 + .63 * abs(lead)) * (.44 + .90 * tuft);
        float release = jet * drive * .334 * layer(POWDER);
        float back = trail * drive * .235 * layer(POWDER);
        float2 outward = wading.xy * (.45 + .30 * drive) + right * clamp(x * 4.45 + .35 * lead, -1.17, 1.17);
        float3 sprayDir = float3(outward.x, .22 + .33 * drive + .34 * heel, outward.y);
        float2 wake = -wading.xy * (.46 + .25 * drive) + right * clamp(x * 3.8, -.69, .69);
        float3 drift = float3(wake.x, .51 + .49 * drive, wake.y);
        target = (target * amount + sprayDir * release + drift * back) / (amount + release + back + .00001);
        amount += release + back;
    }
    // A few grains lift above freshly broken patches near the boot.
    if (bedMotion.x > 0. && abs(above - .046) < .166 && maxAbs(p.xz) < .5 * FIELD_SIZE)
    {
        float3 sheet = surfaceFlow.SampleLevel(linearClamp, nearUV(p.xz), 0).xyz;
        float drift = smoothstep(.0008, .013, sheet.x * length(sheet.yz));
        float wisp = .106 * layer(POWDER) * drift * exp(-square((above - .045) / .064));
        float3 sprayDir = float3(sheet.y, .28 + .58 * tuft, sheet.z);
        target = lerp(target, sprayDir, wisp / (amount + wisp + .00001));
        amount += wisp;
    }
    float3 q = p * 13.7 + float3(.91, .42, -.57) * clockTime() * 3;
    float3 curl = sin(q.yzx + cos(q.zxy * .66)) - cos(q.zxy + sin(q.yzx * .52));
    air.xyz = lerp(air.xyz, wind, stepSize * 1.46);
    air.y -= stepSize * (.63 + 3.21 * saturate(air.w));
    air.xyz += curl * stepSize * (.56 + 3.37 * saturate(air.w));
    air.xyz = lerp(air.xyz, target + curl * .59, saturate(amount * stepSize * 73));
    air.w = air.w * exp(-3.13 * stepSize) + amount * stepSize * 31;
    uint streak = trails[id];
    if (streak != 0)
    {
        float strength = (streak >> 24) * (1. / 255) * layer(POWDER);
        float3 velocity = (float3(streak & 255, (streak >> 8) & 255, (streak >> 16) & 255) * (1. / 255) - .5) * 16;
        air.xyz = lerp(air.xyz, velocity * .68, 1 - exp(-strength * stepSize * 24.));
        air.w += stepSize * strength * 3.59;
    }
    float3 normal = relative / max(.001, length(relative));
    if (length(relative) < ball.w + .028)
    {
        air.xyz += (1.1 * max(0., dot(wake.xyz - air.xyz, normal))) * normal;
        air.w *= .15;
    }
    if (above < cell)
    {
        air.y = max(0., air.y);
        air.w *= smoothstep(-cell, cell, above);
    }
    float3 fade = saturate((.5 - abs((id + .5) / airSize - .5)) * 22);
    newAir[id] = clamp(air * fade.x * fade.y * fade.z, -7., 7.);
}

int3 inside(int3 p)
{
    return clamp(p, 0, int3(airSize) - 1);
}

static const int3 X = int3(1, 0, 0), Y = int3(0, 1, 0), Z = int3(0, 0, 1);

[numthreads(4,4,4)]
void divergenceCS(int3 p : SV_DispatchThreadID)
{
    float3 dx = vapor[inside(p + X)].xyz - vapor[inside(p - X)].xyz;
    float3 dy = vapor[inside(p + Y)].xyz - vapor[inside(p - Y)].xyz;
    float3 dz = vapor[inside(p + Z)].xyz - vapor[inside(p - Z)].xyz;
    float3 curl = float3(dy.z - dz.y, dz.x - dx.z, dx.y - dy.x);
    newAir[p] = .5 * float4(dx.x + dy.y + dz.z, curl);
}

[numthreads(4,4,4)]
void pressureCS(int3 p : SV_DispatchThreadID)
{
    scalar[p] = (pressureField[inside(p - X)] + pressureField[inside(p + X)] + pressureField[inside(p - Y)]
                 + pressureField[inside(p + Y)] + pressureField[inside(p - Z)] + pressureField[inside(p + Z)]
                 - divergenceField[p].x)
                / 6.;
}

[numthreads(4,4,4)]
void projectCS(int3 p : SV_DispatchThreadID)
{
    float4 v = vapor[p];
    v.xyz -= .5
             * float3(pressureField[inside(p + X)] - pressureField[inside(p - X)],
                      pressureField[inside(p + Y)] - pressureField[inside(p - Y)],
                      pressureField[inside(p + Z)] - pressureField[inside(p - Z)]);
    // Vorticity confinement restores small eddies lost to interpolation.
    float3 axis = float3(length(divergenceField[inside(p + X)].yzw) - length(divergenceField[inside(p - X)].yzw),
                         length(divergenceField[inside(p + Y)].yzw) - length(divergenceField[inside(p - Y)].yzw),
                         length(divergenceField[inside(p + Z)].yzw) - length(divergenceField[inside(p - Z)].yzw));
    v.xyz += cross(axis / max(.001, length(axis)), divergenceField[p].yzw) * min(dt(), .042) * 9.1;
    newAir[p] = clamp(v, -8, 8);
}

float4 plumeLayer(Screen i, float3 v, float maxT)
{
    float3 nearBox = (airOrigin.xyz - eye()) / v;
    float3 farBox = (airOrigin.xyz + airSize * airOrigin.w - eye()) / v;
    float3 a = min(nearBox, farBox), b = max(nearBox, farBox);
    float t0 = max(max(max(a.x, a.y), a.z), 0), t1 = min(min(min(b.x, b.y), b.z), maxT);
    if (t0 >= t1 || airShift.w <= 0)
        return 0;
    float stride = max(.028 / length(v), (t1 - t0) / 112.);
    float start = t0 + stride * random01(id2(int2(i.pos.xy)));
    float forward = pow(saturate(dot(normalize(v), sun())), 5);
    float opacity = 0;
    float3 light = 0;
    [loop] for (float t = start; t < t1 && opacity < .994; t += stride)
    {
        float3 p = eye() + t * v;
        float3 q = (p - airOrigin.xyz) / (airOrigin.w * airSize);
        float4 air = vapor.SampleLevel(linearClamp, q, 0);
        if (air.w < .008)
            continue;
        float2 advect = (p.xy + .63 * p.zy - .078 * air.xy) * 29;
        float ragged = .94 + .65 * noise(advect * .47) + .51 * noise(advect * 1.57);
        float scatter = 1 - exp(-stride * length(v) * air.w * 6.86 * max(.1, ragged));
        float tree = treeShadow(p, .117);
        // The soft component comes from a wider cone around the light,
        // keeping some of the sun's warmth inside a shadowed curl of powder.
        float bounce = treeShadow(p + float3(0, .15, 0), .48);
        float shade = pastBall(p) * tree;
        float3 l = sun() / (airOrigin.w * airSize);
        float other =
            vapor.SampleLevel(linearClamp, q + .12 * l, 0).w + vapor.SampleLevel(linearClamp, q + .26 * l, 0).w;
        float direct = shade * (.092 + .56 * forward) * exp(-1.37 * other);
        float diffuse = bounce * (.018 + .12 * forward) * exp(-.51 * other);
        float3 lit = ambient() * (1.23 + .21 * tree + .48 * forward) + sunColor() * (direct + diffuse);
        light += (1 - opacity) * lit * scatter;
        opacity += (1 - opacity) * scatter;
    }
    return float4(light, opacity) * layer(POWDER);
}

// Wind strips the finest grains from exposed crests. Trace this shallow
// suspended layer independently of the moving impact volume so it can also
// cross old tracks after the ball has gone to sleep.
float4 driftingSnow(Screen i, float3 v, float maxT)
{
    float strength = layer(STREAM) * smoothstep(1.05, 6.45, weather.x);
    if (strength < .001 || (v.y > .21 && eye().y > .78))
        return 0;
    float range = min(9.0, maxT);
    float stride = range / 36.;
    float jitter = random01(id2(int2(i.pos.xy) + 31));
    float forward = pow(saturate(dot(normalize(v), sun())), 5.);
    float3 light = 0;
    float opacity = 0;
    float2 crosswind = float2(-windAxis.y, windAxis.x);
    [loop] for (int k = 0; k < 36; ++k)
    {
        float t = stride * (k + jitter);
        float3 p = eye() + t * v;
        float bed = height(p.xz);
        float h = p.y - bed;
        if (h < 0. || h > .53)
            continue;
        float2 uv = float2(dot(windAxis, p.xz), dot(crosswind, p.xz));
        float incoming = height(p.xz - .21 * windAxis) - bed;
        float lee = smoothstep(-.017, .086, incoming);
        float roughness = memoryAt(p.xz - .127 * windAxis).z;
        float lift = lerp(.058, .136, lee) + .061 * roughness;
        float2 flow = uv - float2(.53 * weather.z, 0);
        float curl = noise(flow * float2(.73, 1.66) + bed * 1.6);
        flow.y += .13 * curl + .047 * sin(uv.x * 4 + uv.y * 11);
        float coarse = noise(flow * float2(.47, 3.12));
        float fine = noise((flow - float2(.117 * weather.z, 0)) * float2(1.83, 10.36) + h * 2.6);
        float wisps = smoothstep(-.34, .73, coarse + .57 * fine + .29 * curl);
        float z = (h - .025 - .039 * lee * curl) / lift;
        float density = wisps * exp(-z * z) * (.43 + 1.39 * lee + .42 * roughness) * strength;
        float scatter = 1 - exp(-stride * length(v) * density * 1.57 * smoothstep(9., 6., t));
        float4 lit = lighting.SampleLevel(linearClamp, nearUV(p.xz), 0);
        float shade = lit.a * (.59 + .41 * lit.r) * pastBall(p);
        float3 local = ambient() * 1.62 + sunColor() * (.072 + .42 * forward) * (.064 + .936 * shade);
        light += (1 - opacity) * local * scatter;
        opacity += (1 - opacity) * scatter;
    }
    return float4(light, opacity);
}

float4 cloudPS(Screen i) : SV_Target
{
    float3 v = ray(i.uv);
    float maxT = sceneZ(i.uv);
    float4 cloud = plumeLayer(i, v, maxT);
    return cloud + (1 - cloud.w) * driftingSnow(i, v, maxT);
}
