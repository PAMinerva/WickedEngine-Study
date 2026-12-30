#ifndef SNOW_FRAGMENTS
#define SNOW_FRAGMENTS

Texture2D<float> clodDepth : register(t11);

// A light-space crop fitted to the thin interactive layer, independent
// of the much larger tree and mountain shadow frusta. Reversed Z.
float4 shadowClip(float3 p)
{
    float3 q = mul(lightMatrix, float4(p, 1)).xyz;
    q.x *= 42. / (FIELD_SIZE * 1.43);
    q.y = (q.y * 26. + 2. * (3.8 - .28) * length(sun().xz)) / (4.8 + 23. * sun().y);
    return float4(q, 1);
}

float fragmentLight(float3 p)
{
    if (fragments.x < .5 || maxAbs(p.xz) > FIELD_SIZE * .5)
        return 1.;
    float3 q = shadowClip(p).xyz;
    if (maxAbs(q.xy) > .998)
        return 1;
    uint w, h;
    clodDepth.GetDimensions(w, h);
    float2 at = (q.xy * float2(.5, -.5) + .5) * float2(w, h) - .5;
    int2 cell = int2(floor(at));
    float4 z = float4(clodDepth.Load(int3(cell, 0)), clodDepth.Load(int3(cell + int2(1, 0), 0)),
                      clodDepth.Load(int3(cell + int2(0, 1), 0)), clodDepth.Load(int3(cell + 1, 0)));
    float4 open = smoothstep(-.00008, .00010, q.z - z + .000076);
    float2 f = frac(at);
    float shade = lerp(lerp(open.x, open.y, f.x), lerp(open.z, open.w, f.x), f.y);
    return lerp(1, .18 + .82 * shade, layer(DEFORM));
}
#endif
