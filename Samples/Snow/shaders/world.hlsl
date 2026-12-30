#define TREE_CASCADE
#define SNOW_SURFACE
#include "common.hlsli"

float3 skyAt(float3 v)
{
    float cosine = clamp(dot(v, sun()), -1, 1);
    float a = acos(cosine), high = max(0., v.y);
    float3 base = lerp(horizon.rgb, zenith.rgb, 1 - exp(-high * 5.58));
    float glow = .048 * exp(-3.6 * a) + .244 * exp(-12.4 * a);
    float3 warm = sunColor();
    // Two layers of high cloud. Sample the horizontal cloud plane, with
    // wind shear and a separate sheared high-frequency veil of ice.
    float2 patch = v.xz / (.105 + high);
    float2 flow =
        float2(.656 * patch.x + .755 * patch.y, .755 * patch.x - .656 * patch.y) + float2(clockTime() * .0028, 0);
    float shear = fbm(flow * .85 + 3);
    float2 stem = float2(flow.x * .97 + shear * .95, flow.y * 4.18 + shear * .98) + float2(6.7, 1.3);
    float filaments = fbm(stem * .86) + .42 * fbm(stem * float2(3.21, 4.21) + shear * 1.6) + .115 * noise(stem * 15);
    float cirrus = smoothstep(.04, .77, filaments);
    cirrus *= smoothstep(.013, .18, high) * smoothstep(.9, .43, high) * (1 - skyLight.a);
    float forward = pow(saturate(cosine), 5.);
    float3 cloud = base * .83 + warm * float3(.058, .063, .082) * (.32 + 1.6 * forward + 3 * pow(forward, 13.));
    base = lerp(base, cloud, cirrus * .17);
    // Keep the solar disc of the HDR sky aligned with the simulated light.
    // The alpenglow colours and the night sky still follow the live weather.
    const float3 calibration = float3(.613037, .0813, .357);
    float2 horizontal = normalize(sun().xz);
    float azimuth = atan2(dot(v.xz, float2(horizontal.y, -horizontal.x)), dot(v.xz, horizontal));
    float altitude = asin(clamp(high, 0., 1.));
    float tilt = asin(saturate(sun().y)) - calibration.y;
    float2 uv = float2(calibration.x + azimuth / TAU, .5 - max(.0, altitude - tilt) / PI_S);
    float3 skySample = min(3.35, hdr.SampleLevel(anisoWrap, uv, 0).rgb * calibration.z);
    float photo = (1 - skyLight.a) * (1 - sunlight.a) * smoothstep(.42, .10, sun().y);
    float3 balanced = skySample * lerp(float3(1.38, .67, .52), float3(1., .96, 1.08), smoothstep(.038, .098, sun().y));
    base = lerp(base, balanced, (.31 + .21 * smoothstep(.14, .44, a)) * photo);
    base += warm * glow;
    float halo = a - .384;
    float3 ring = exp(-abs(halo - float3(-.004, 0, .005)) * float3(123, 97, 77));
    ring = lerp(lum(ring).xxx, ring, .51);
    ring += .185 * exp(-max(0., halo) * 22) * smoothstep(-.012, .003, halo);
    float haloGain = lerp(.004, .159, smoothstep(.131, .214, forwardDt.y)) * (1 - skyLight.a);
    base += layer(HALO) * ring * warm * haloGain * (.76 + .18 * shear + .24 * cirrus);
    if (sunlight.a > .01)
    {
        float2 star = v.xz / (v.y + .34) * 520;
        float starry = step(.994, random01(id2(floor(star)))) * exp(-dot(frac(star) - .5, frac(star) - .5) * 18);
        base += starry * sunlight.a * smoothstep(.08, .38, high) * .78;
    }
    float disk = 1 - smoothstep(.00547, .00676, a);
    base += (disk * 18 * (1 - .65 * cirrus) + .24 * exp(-59 * a)) * warm * (1 - skyLight.a);
    return mono(base);
}

float4 skyPS(Screen i) : SV_Target
{
    return float4(skyAt(normalize(ray(i.uv))), 1);
}

struct Vertex
{
    float4 p;
    float4 n;
    float4 detail;
};

struct Instance
{
    float4 pos;
    float4 shape;
    float4 colour;
};

Texture2D<float4> fir : register(t11);
StructuredBuffer<Vertex> geometry : register(t7);
StructuredBuffer<Instance> instances : register(t8);
// The depth texture takes this slot in post. Keep t6 for the outer forest cascade.
StructuredBuffer<float2> branchMotion : register(t9);

struct World
{
    float4 clip : SV_Position;
    float3 p : TEXCOORD0;
    float3 normal : TEXCOORD1;
    float4 info : TEXCOORD2; // material, AO, snow, height
    float3 uv : TEXCOORD3;
};

World branchVS(uint id : SV_VertexID, uint index : SV_InstanceID)
{
    World o;
    Vertex v = geometry[id];
    Instance i = instances[index];
    float2 pose = branchMotion[uint(i.colour.x)];
    float cover = layerAt(COVER, i.pos.xz) * pose.x;
    float lift = pose.y;
    float dip = i.shape.y - lift - .19 * (1 - layer(COVER))
                + .008 * sin(1.67 * clockTime() + i.pos.w * 4 + i.pos.y) * (1 + .44 * weather.x);
    float c = cos(i.pos.w), s = sin(i.pos.w), a = cos(dip), b = sin(dip);
    float3 x = float3(c * a, -b, s * a), y = float3(c * b, a, s * b), z = float3(-s, 0, c);
    float3 local = v.p.xyz;
    float load = i.shape.z * cover;
    if (v.p.w == 1)
    {
        // Snow depth is less sensitive to branch length than its footprint.
        float thickness = clamp(rsqrt(i.shape.x + .055), .73, 2.4);
        local += v.detail.xyz * float3(sqrt(load), load, sqrt(load)) * thickness;
    }
    o.p = i.pos.xyz + (x * local.x + y * local.y + z * local.z) * i.shape.x;
    o.clip = project(o.p);
    o.normal = x * v.n.x + y * v.n.y + z * v.n.z;
    o.info = float4(v.p.w, v.n.w * i.colour.y, load, local.x);
    o.uv = v.detail.xyz;
    return o;
}

World objectVS(uint id : SV_VertexID, uint index : SV_InstanceID)
{
    World o;
    Vertex v = geometry[id];
    o.p = v.p.xyz;
    o.normal = v.n.xyz;
    o.info = float4(v.p.w, v.n.w, 1, v.p.y);
    o.uv = 0;
    if (v.detail.w < 0)
    {
        Instance i = instances[index];
        float c = cos(i.pos.w), s = sin(i.pos.w);
        float3 x = float3(c, 0, s), z = float3(-s, 0, c);
        float3 radial = (x * o.p.x + z * o.p.z) * i.shape.y;
        float height = o.p.y;
        float whorl = .91 + .115 * sin(height * 34 + i.colour.z * 19) + .06 * sin(height * 53 - 71 * i.colour.z);
        radial *= whorl;
        radial.xz += i.colour.xy * height * height * (1.12 - .26 * cos(6 * height + 2 * i.colour.z));
        o.p = i.pos.xyz + (radial + float3(0, o.p.y, 0)) * i.shape.x;
        o.uv = float3(v.detail.xy, dot(radial, sun()) * 6.7);
        o.normal = x * v.n.x + float3(0, v.n.y, 0) + z * v.n.z;
        o.info.z = i.shape.z * layer(COVER);
    }
    o.clip = project(o.p);
    return o;
}

World outerDepthVS(uint id : SV_VertexID, uint index : SV_InstanceID)
{
    World o = objectVS(id, index);
    o.clip = float4(outerCoord(o.p), 1);
    return o;
}

void outerShadowPS(World i)
{
    if (i.info.x < 5.5)
        clip(fir.SampleBias(anisoWrap, i.uv.xy, -.75).a - .23);
    else if (i.info.x < 6.5)
        clip(i.info.z - .33);
}

World branchDepthVS(uint id : SV_VertexID, uint index : SV_InstanceID)
{
    World o = branchVS(id, index);
    o.clip = mul(lightMatrix, float4(o.p, 1));
    return o;
}

World trunkDepthVS(uint id : SV_VertexID)
{
    World o = objectVS(id, 0);
    o.clip = mul(lightMatrix, float4(o.p, 1));
    return o;
}

float3 needles(World i)
{
    if (abs(i.info.x - 1) < .25)
        clip(i.info.z - .13);
    if (abs(i.info.x - 2) < .25)
    {
        uint index = min(7u, uint(i.uv.z * 8));
        float2 uv = (float2(index % 4, index / 4) + float2(.62 * i.uv.x + .5, i.uv.y)) * float2(.25, .5);
        // Keep subpixel needles in the distance without growing dark fringes
        // on the outer edge of the snow. The shadow pass uses the same cut.
        float4 shoot = fir.SampleBias(anisoWrap, uv, -1.16);
        clip(min(.793 - abs(i.uv.x), shoot.a - .456));
        return saturate(shoot.rgb / max(.23, shoot.a));
    }
    return 0;
}

void shadowPS(World i)
{
    needles(i);
}

float3 mountain(World i)
{
    float3 n = normalize(cross(ddy(i.p), ddx(i.p)));
    n *= sign(dot(eye() - i.p, n));
    float2 coords = float2(i.p.x * .73 + i.p.z * .53, i.p.y);
    float ridge = fbm(coords * float2(.38, .19) + .92 * noise(i.p.xz * .19));
    float veins = noise(coords * float2(2.56, .74));
    float snow = smoothstep(.40, .81, n.y + ridge * .44 + .21 * veins + .13);
    float l = saturate(dot(n, sun()));
    float slope = saturate(n.y);
    float3 c = skyLight.rgb * (.62 + .54 * slope) + sunColor() * (.024 + .42 * l * l);
    float altitude = saturate((i.p.y + 3.) / max(1., length(i.p) * .23));
    float face = smoothstep(-.05, .72, n.y + ridge * .21);
    c *= .77 + .23 * face;
    float lee = smoothstep(.03, .56, -dot(n.xz, sun().xz));
    c *= 1 - .14 * lee * (1 - snow);
    c *= lerp(float3(.14, .155, .19), 1, snow) * (.93 + veins * .075);
    float forward = pow(saturate(dot(normalize(i.p - eye()), sun())), 7.);
    float3 haze =
        lerp(horizon.rgb * (.79 - .19 * altitude), horizon.rgb * float3(.95, .87, .68) + sunColor() * .13, forward);
    float dist = length(i.p - eye()) * (.79 - .38 * smoothstep(.02, .23, i.p.y / length(i.p)));
    return lerp(c, haze, 1 - exp(-dist * horizon.a * 1.19));
}

float4 objectPS(World i) : SV_Target
{
    if (abs(i.info.x - 4) < .25)
        return float4(mountain(i), 1);
    if (i.info.x > 4.5)
    {
        float3 n = normalize(i.normal);
        float4 tex = fir.SampleBias(anisoWrap, i.uv.xy, -.75);
        float visibility = outerLight(i.p + n * .033) * (.53 + .47 * saturate(i.uv.z + .64));
        float brightness = .04 + .86 * saturate(dot(n, sun()));
        float3 indirect = ambient() * (.65 + .54 * saturate(n.y));
        float3 radiance = indirect + sunColor() * visibility * brightness * .52;
        float3 c;
        if (i.info.x < 5.5)
        {
            clip(tex.a - .224);
            float frost = saturate(.34 + .99 * tex.g + .26 * n.y + .20 * noise(i.p.xz * 4.8) - .21);
            c = lerp(tex.rgb * tex.rgb * 1.24, .71, frost * saturate(i.info.z) * .67);
        }
        else if (i.info.x < 6.5)
        {
            float powder = fbm(i.p.xz * 4.4 + i.p.y * 2) + .32 * noise(i.p.xy * 26);
            clip(i.info.z + powder * .68 - .42);
            c = .87 + .24 * powder;
        }
        else
            c = float3(.087, .057, .032);
        return float4(mist(c * i.info.y * radiance, i.p), 1);
    }
    float3 shoot = needles(i);
    float3 n = normalize(i.normal);
    float3 v = normalize(eye() - i.p);
    float3 geometric = normalize(cross(ddy(i.p), ddx(i.p)));
    float crust = abs(i.info.x - 1) < .25 ? 1 : 0;
    n = normalize(lerp(n, geometric * sign(dot(geometric, n)), .175 * crust));
    float2 uv = i.p.xz + float2(.21, 1) * i.p.y;
    float d = distance(eye(), i.p);
    float m = fbm(uv * 16);
    float2 pores = snowTangent.Sample(anisoWrap, uv * .86).rg * 2 - 1;
    n = normalize(n + float3(pores.x, pores.y, -pores.y) * crust * .89);
    float mottled = .92 + .22 * m + .11 * noise(uv * 63);
    float ao = lerp(.13, 1., saturate(i.info.y * (.72 + .56 * i.info.w)));
    float shadow = treeShadow(i.p + n * .022, .036);
    float ndl = saturate(dot(n, sun()) * .88 + .12);
    float toward = pow(saturate(dot(-v, sun())), 5.);
    float3 direct = sunColor() * (shadow * ndl);
    float3 env = ambient() * (.43 + .75 * saturate(n.y * .82 + .39));
    float3 c;
    if (i.info.x < .25)
    {
        c = (direct * .26 + env * .58) * float3(.19, .109, .056) * (.87 + .4 * noise(i.p.xz * 82 + i.p.y * .71));
    }
    else
    {
        float3 leaf = lerp(float3(.054, .09, .07), float3(.099, .161, .101), shoot.g);
        leaf = lerp(leaf, float3(.151, .082, .038), shoot.b);
        float translucency = saturate(shoot.r * 1.52 + .22);
        float3 green =
            leaf * (env + .27 * ambient() + sunColor() * shadow * (.044 + .117 * ndl + .24 * toward)) * translucency;
        green += layer(COVER) * float3(.006, .009, .014);
        float dust = smoothstep(.22, .74, .38 * n.y + fbm(uv * 5 + 4) * .68 + m * .35 + .131 * shoot.g);
        green = lerp(green, env * .88 + direct * .44, saturate(dust * i.info.z * .74));
        float fringe = pow(1 - saturate(abs(dot(n, v))), 2);
        float scatter = .163 * layer(SCATTER) * toward * saturate(1.34 - i.info.z * .54);
        float wrap = saturate(.6 + dot(n, sun()) * .5);
        float3 snow =
            env * 1.24 + direct * .64 + sunColor() * shadow * (.014 + scatter * (.42 + 1.05 * wrap + fringe * .89));
        snow += float3(.009, .011, .017) * (.42 + wrap * .61);
        float cover = abs(i.info.x - 1) < .25 ? smoothstep(.08, .28, i.info.z + (.19 * m)) : 0;
        c = lerp(green, snow, cover) * ao * mottled;
        c += sunColor() * shadow * toward * (.032 + .061 * fringe) * (1 - cover);
    }
    return float4(mist(c, i.p), 1);
}

World ballVS(uint id : SV_VertexID)
{
    World o = (World)0;
    float3 p = geometry[id].n.xyz;
    o.uv = p;
    float3 n = turnBall(p);
    o.normal = n;
    float snow = coating.SampleLevel(linearClamp, ballUV(p), 0);
    float latitude = acos(clamp(p.y, -1., 1.)) / PI_S;
    float joint = exp(-square((abs(latitude - .451) - .072) / .006));
    o.p = ball.xyz + n * (ball.w + .018 * snow * layer(COVER) - .00144 * joint);
    o.clip = project(o.p);
    return o;
}

float4 ballPS(World i) : SV_Target
{
    float3 outward = normalize(i.normal);
    float3 v = normalize(eye() - i.p);
    float3 local = normalize(i.uv);
    float latitude = acos(clamp(local.y, -1., 1.)) / PI_S;
    float stripe = abs(latitude - .451);
    float aa = max(.0004, fwidth(latitude) * .68);
    float band = 1 - smoothstep(.072 - aa, .072 + aa, stripe);
    float stitch = 1 - smoothstep(.00125 - aa, .00125 + aa, abs(stripe - .059));
    float3 paint = lerp(float3(.82, .034, .014), float3(.79, .72, .56), band);
    paint = lerp(paint, float3(.049, .078, .081), stitch);
    float seam = abs(frac(atan2(local.x, local.z) * 1.27324 + .5) - .5);
    float2 uv = ballUV(local);
    float2 rubber = uv * float2(7.5, 3.8);
    float wear = fbm(rubber * 2 + 8) + .22 * noise(uv * 273.);
    float pores = noise(uv * float2(592, 296)) + .32 * noise(uv * float2(1377, 689));
    float panel = 1 - smoothstep(.0, .012, seam);
    float groove = (stripe - .072) * 255;
    float weld = exp(-square(groove));
    float scratch = smoothstep(.53, 1.1, wear + .57 * noise(uv * float2(61, 1530)));
    paint = lerp(paint, float3(.52, .38, .28), .29 * scratch);
    paint *= 1 - .26 * panel * (1 - band) - .27 * weld + .072 * wear + .066 * pores;
    float3 right = normalize(turnBall(float3(local.z, 0, -local.x)) + 1e-6);
    float3 down = cross(outward, right);
    float2 perturb = float2(noise(uv * float2(781, 388)), pores);
    float indent = -.385 * weld * groove * sign(latitude - .451);
    float3 up = normalize(outward + right * (.054 * perturb.x + .061 * panel) + down * (.052 * perturb.y + indent));
    float3 reflected = reflect(-v, up);
    paint = lerp(float3(.11, .076, .04), paint, smoothstep(.01, .015, latitude));
    float above = i.p.y - height(i.p.xz);
    float open = saturate(.125 + above / .235);
    float shadow = treeShadow(i.p, .087) * smoothstep(.0, .095, above);
    float ndl = saturate(dot(up, sun()));
    float3 reflectedLight = skyAt(float3(reflected.x, max(.0, reflected.y), reflected.z));
    // Snow bounce, directional sky fill, and the silhouette of the stand
    // reflected in the clear rubber coat. Roughness rises close to a weld.
    float forest = 0;
    [unroll] for (int k = 0; k < TREE_COUNT; k++)
    {
        float2 delta = treeState[k].zw - i.p.xz;
        float along = dot(delta, reflected.xz);
        float side = abs(dot(delta, float2(-reflected.z, reflected.x)));
        float span = 1.65 * (1. - saturate((along * reflected.y + i.p.y) * .112));
        if (along > 0)
            forest = max(forest, smoothstep(-.51, .61, span - side) * smoothstep(.056, .2, span));
    }
    float3 bounced = ambient() * .86 + sunColor() * (.026 + .114 * shadow);
    float3 env = lerp(bounced * .65, ambient() * 1.14, up.y * .5 + .5);
    float wrap = saturate((dot(up, sun()) + .54) * .6);
    env += sunColor() * .019 * wrap;
    float3 c = paint * (env * open + sunColor() * ndl * .51 * shadow);
    float fresnel = .037 + .77 * pow(1 - saturate(dot(up, v)), 5.);
    float spec = saturate(dot(reflected, sun()));
    float3 reflectedSky = reflectedLight * (1 - .79 * forest);
    float3 surroundings = lerp(bounced, reflectedSky, smoothstep(-.035, .16, reflected.y));
    c = lerp(c, surroundings, fresnel * open * (.83 + .12 * pores));
    float gloss = saturate(.79 + .12 * wear - .36 * weld);
    c += sunColor() * shadow * (3.12 * pow(spec, 350. + 640 * gloss) + .16 * pow(spec, 55.));
    float patches =
        fbm(local.xy * 7 + local.z * 5) + .46 * noise(local.zy * 39) + .33 * noise(local.xz * 126) + .26 * pores;
    float gathered = coating.SampleLevel(linearClamp, ballUV(local), 0);
    float cover = smoothstep(.135, .291, gathered + .156 * patches + (.37 - open) * .93);
    cover *= layer(COVER);
    return float4(mist(lerp(c, (env * open + sunColor() * ndl * shadow) * (.93 + .15 * patches), cover), i.p), 1);
}
