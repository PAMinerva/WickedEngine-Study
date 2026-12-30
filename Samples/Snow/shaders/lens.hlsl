#include "common.hlsli"
Texture2D<float> meshDepth : register(t7);
Texture2D<float4> cloudBuffer : register(t11);
Texture2D<float4> bloom1 : register(t12);
Texture2D<float4> bloom2 : register(t13);
Texture2D<float4> bloom3 : register(t14);

// Short-radius ambient obscurance across material and geometry boundaries.
// Use metre distances to retain the same apparent scale in the macro shot.
float contact(float2 uv, float z, float3 relative, float3 normal)
{
    float radius = clamp(z * .061, .024, .35);
    float pixels = viewport.y / (2 * upTan.w * z);
    float occluded = 0;
    [unroll] for (int k = 0; k < 12; k++)
    {
        float a = k * 2.39996323;
        float2 offset = float2(cos(a), sin(a));
        float r = .04 + .96 * square((k + .5) / 12.);
        float2 q = uv + round(offset * (r * radius * pixels + .93)) * viewport.zw;
        float sampleZ = sceneZ(q);
        float3 delta = ray(q) * sampleZ - relative;
        float length2 = dot(delta, delta);
        float cosine = (dot(delta, normal) - radius * .011) * rsqrt(max(1.e-8, length2));
        occluded += saturate(cosine - .085) * saturate(1 - length2 / square(radius));
    }
    return saturate(occluded / 12.);
}

// The camera depth resolves the visible outer surface of the loaded
// hiker. Select the nearest animated leg segment and sample the coating
// in its rest frame so specks follow the leather and fabric, even in air.
float3 bootSnow(float3 color, float3 pos, float3 n, float visibility)
{
    if (pos.y > max(bootCover.z, bootCover.w) + .87 || max(bootCover.x, bootCover.y) <= .012)
        return color;
    float best = .020;
    float3 coord = 0;
    float above = 1.;
    float level = 0;
    [unroll] for (int j = 0; j < 6; ++j)
    {
        float3 p = mul(legSpace[j], float4(pos, 1)).xyz;
        uint part = j % 3;
        float3 delta = p;
        if (part == 0)
        {
            delta.y -= clamp(p.y, -.049, .046);
            delta.z -= clamp(p.z, -.016, .14) * smoothstep(.08, -.013, p.y);
        }
        else
            delta.y -= clamp(p.y, -.393, 0.);
        float d = dot(delta, delta);
        if (d < best)
        {
            best = d;
            coord = p + float(j) * 2.71;
            above = p.y + .106 + float(part) * .393;
            level = bootCover[j / 3];
        }
    }
    float strength = smoothstep(.018, .14, level);
    float cover = level - above;
    if (cover < -.155 || strength < .002)
        return color;
    coord = mul(float3x3(.80, .36, -.48, -.6, .48, -.64, 0., .8, .6), coord);
    float mote = crumbs(coord * 264.);
    float flecks = crumbs(coord * 92.4 + 19.);
    float clusters = crumbs(coord * 21.3);
    float broken = .29 * clusters + .247 * flecks + .34 * mote;
    float adhesion = smoothstep(-.074, .161, cover + .052 * clusters);
    float scuff = .19 * smoothstep(.107, .027, above);
    float mask = smoothstep(.45, .803, .51 * adhesion + broken + scuff);
    mask += .092 * adhesion * (1. - mask);
    float facing = saturate(.72 * dot(n, sun()) + .18);
    float shadow = lerp(.24, 1., smoothstep(.005, .145, pos.y - untouched(pos.xz)));
    float3 light = ambient() * (.48 + .26 * n.y) + sunColor() * (.14 * facing * visibility * shadow);
    float3 dust = light * (.88 + .16 * mote + .086 * flecks);
    return lerp(color, dust, strength * mask * (.42 + .37 * adhesion));
}

float4 combinePS(Screen i) : SV_Target
{
    float4 puff = cloudBuffer.SampleLevel(linearClamp, i.uv, 0);
    float3 color = hdr.SampleLevel(linearClamp, i.uv, 0).rgb;
    float z = sceneZ(i.uv);
    // Single scattering through gaps in the canopy. March the collimated
    // component in world space so the trees genuinely occlude its shafts.
    float3 direction = ray(i.uv);
    float3 relative = direction * z;
    float3 norm = normalize(direction);
    float3 n = cross(ddy(relative), ddx(relative));
    n = n * rsqrt(max(1.e-20, dot(n, n))) * sign(-dot(n, norm));
    if (z < 30. && layer(SCATTER) > .01)
    {
        float occlusion = contact(i.uv, z, relative, n);
        color *= 1 - occlusion * float3(.87, .75, .66) * layer(SCATTER);
    }
    if (walker.w > .5 && z < 19.)
    {
        float hiker = linearDepth(meshDepth.Load(int3(i.pos.xy, 0)));
        if (abs(hiker - z) < .0017)
        {
            float visibility = treeShadow(eye() + relative, .149) * pastBall(eye() + relative);
            color *= lerp(float3(.45, .55, .72), 1, visibility);
            color = bootSnow(color, eye() + relative, n, visibility);
        }
    }
    float cosine = dot(norm, sun());
    if (cosine > .71 && z > 1 && skyLight.a < .99)
    {
        float distance = min(z * length(direction), 22.);
        float stride = distance / 20.;
        float start = stride * random01(id2(int2(i.pos.xy)));
        float integrated = 0;
        [unroll] for (int k = 0; k < 20; k++)
        {
            float3 p = eye() + norm * (start + k * stride);
            float3 q = lightCoord(p);
            float treeZ = spruceDepth.SampleLevel(linearClamp, q.xy, 0);
            float open = smoothstep(-.001, .001, q.z - treeZ + .00048);
            integrated += open * exp(-.51 * max(.0, p.y - .63)) * stride;
        }
        float phase = .25 * pow(saturate(cosine), 12) + .71 * pow(saturate(cosine), 67);
        color += sunColor() * integrated * phase * horizon.a * (1 - skyLight.a) * smoothstep(.71, .81, cosine);
    }
    float blur = abs(1. - z / lens.x) * lens.y * viewport.y / max(.005, z);
    return float4(color * (1 - puff.w) + puff.xyz, min(blur, 24.));
}

float4 blurPS(Screen i) : SV_Target
{
    uint w, h;
    hdr.GetDimensions(w, h);
    float3 sum = 0;
    [unroll] for (int k = 0; k < 13; ++k)
    {
        float2 offset = float2(cos(2.4 * k), sin(2.4 * k)) * sqrt(k / 12.) * 4.2 / float2(w, h);
        sum += hdr.SampleLevel(linearClamp, i.uv + offset, 0).rgb;
    }
    return float4(sum / 13., 1);
}

float3 focusBlur(float2 uv)
{
    float4 center = hdr.SampleLevel(linearClamp, uv, 0);
    if (center.a < .62)
        return center.rgb;
    float3 sum = center.rgb;
    float weight = 1;
    float noiseOffset = random01(id2(int2(uv * viewport.xy))) * 6.28;
    int count = center.a < 2 ? 8 : (center.a < 6 ? 22 : 47);
    [loop] for (int k = 0; k < count; ++k)
    {
        float a = k * 2.39996323 + noiseOffset;
        float r = sqrt((k + .5) / count) * center.a;
        float4 c = hdr.SampleLevel(linearClamp, uv + float2(cos(a), sin(a)) * r * viewport.zw, 0);
        float w = smoothstep(r - 1., r + 1., c.a);
        sum += c.rgb * w;
        weight += w;
    }
    return sum / weight;
}

float4 finishPS(Screen i) : SV_Target
{
    float3 c = focusBlur(i.uv);
    float3 bloom = bloom1.SampleLevel(linearClamp, i.uv, 0).rgb * .26
                   + bloom2.SampleLevel(linearClamp, i.uv, 0).rgb * .34
                   + bloom3.SampleLevel(linearClamp, i.uv, 0).rgb * .40;
    c += bloom * .049;
    float2 q = (i.uv - lens.zw) * float2(viewport.x * viewport.w, 1);
    float r = length(q);
    if (all(abs(lens.zw - .5) < .51))
    {
        float open = 0;
        [unroll] for (int k = 0; k < 7; k++) open +=
            step(440., sceneZ(lens.zw + .004 * float2(cos(k * 2.4), sin(k * 2.4)))) / 7.;
        float angle = atan2(q.y, q.x);
        float star = pow(abs(cos(angle * 7 + .35)), 90) * (.62 + .38 * sin(angle * 3 + 1));
        c += sunColor() * open * (1 - skyLight.a)
             * (.124 * exp(-r * 33) + .042 * exp(-r * 8) + .076 * star * exp(-r * 9.4) * smoothstep(0, .02, r));
    }
    float2 edge = (i.uv - .5) * float2(.94, 1);
    c *= sunDir.w * (1 - .39 * dot(edge, edge));
    float3 x = pow(max(0., c), 1.42);
    x = saturate(1.027 * x / (x + .414));
    float3 srgb = lerp(12.92 * x, 1.055 * pow(x, 1. / 2.4) - .055, step(.0031308, x));
    float grain = random01(id2(int2(i.pos.xy))) - .5;
    return float4(srgb + grain / 245., 1);
}
