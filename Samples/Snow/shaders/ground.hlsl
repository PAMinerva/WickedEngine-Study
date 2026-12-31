#include "snowMaterial.hlsli"

struct SurfacePoint
{
    float4 clip : SV_Position;
    centroid float3 p : TEXCOORD0;
    centroid float2 finer : TEXCOORD1;
    centroid float4 fold : TEXCOORD2;
};

SurfacePoint terrainVS(uint id : SV_VertexID)
{
    const int across = 256;
    int2 cell = int2(id % (across + 1), (id / (across + 1)) % (across + 1)) - across / 2;
    int level = id / ((across + 1) * (across + 1));
    float spacing = field.z * exp2(float(level) - stampInfo.y);
    float2 centre = round(focus.xy / (spacing * 2)) * 2;
    float2 grid = centre + cell;
    float edge = maxAbs(cell) / (across * .5);
    float2 p = lerp(grid, floor(grid * .5 + .25) * 2, smoothstep(.80, .965, edge)) * spacing;
    SurfacePoint o;
    o.finer = level == 0 ? 9 : (p / spacing - round(focus.xy / spacing)) / (across * .25);
    o.p = float3(p.x, crustHeight(p), p.y);
    o.fold = ledge(p);
    o.p.xz += o.fold.xy;
    o.clip = project(o.p);
    return o;
}

float4 terrainPS(SurfacePoint i) : SV_Target
{
    float2 p = i.p.xz - i.fold.xy;
    float3 pos = i.p;
    float3 toEye = eye() - pos;
    float d = length(toEye);
    clip(maxAbs(i.finer) - .995);
    clip(LAND_SIZE * .498 - maxAbs(p));
    float border = farBorder(p);
    float3 n = surfaceNormal(p, lerp(field.z * .73, .112, border));
    if (stampInfo.y > 0 && d < 1.38)
        n = normalize(lerp(n, crustNormal(p), smoothstep(1.37, .48, d) * .58));
    // Inverse transpose of the local shear. Keep the snow and its
    // lighting cache in the original coordinates of the broken layer.
    n.y -= dot(i.fold.zw, n.xz);
    return snowMaterial(pos, normalize(n), uint2(i.clip.xy), float3(p.x, pos.y, p.y), 0., 1., 0., p);
}
