#include "globals.hlsli"
#include "shadowHF.hlsli"
#define TREE_CASCADE
#define SNOW_SURFACE
#define SNOW_BED
#include "common.hlsli"
#include "fragments.hlsli"

// Imported objects use the engine's directional shadow atlas, with the same
// cascade selection as lightingHF. Trees have a separate static depth map.
float characterShadow(float3 p, uint2 pixel)
{
    if (walker.w < .5)
        return 1;
    ShaderEntityIterator lights = directional_lights();
    if (lights.first_item() >= lights.end_item())
        return 1;
    ShaderEntity l = load_entity(lights.first_item());
    if (!l.IsCastingShadow())
        return 1;
    for (uint i = 0; i < l.GetShadowCascadeCount(); ++i)
    {
        float3 ndc = mul((float3x4)load_entitymatrix(l.GetMatrixIndex() + i), float4(p, 1)).xyz;
        float3 coord = clipspace_to_uv(ndc);
        if (is_saturated(coord))
            return shadow_2D(l, ndc.z, coord.xy, i, pixel).x;
    }
    return 1;
}

// An overhead shadow texel can span many centimetres on a steep face.
// Trace from the actual receiver (wall or fragment). Return visibility
// for the narrow solar disc and for the wider lobe diffused by the snow.
float2 cutShadow(float3 pos)
{
    float2 fade = 1.;
    float t = .018;
    [loop] for (int i = 0; i < 21; ++i)
    {
        float3 q = pos + t * sun();
        float gap = q.y - height(q.xz) + .0013;
        float2 width = float2(.0023, .011) + min(float2(.040, .091), t * float2(.024, .061));
        fade = min(fade, smoothstep(-width, width, gap));
        if (fade.y == 0.)
            break;
        t += max(.021, t * (t > .67 ? .37 : .17));
    }
    return fade;
}

// Re-project the loaded snow normal map at constant world scale. The mean
// of the scan is slightly tilted; remove it before blending the three axes.
float2 snowSlope(float2 uv, float2 dx, float2 dy)
{
    return (snowTangent.SampleGrad(anisoWrap, uv, dx, dy).rg - float2(.576, .423)) * 2.;
}

float3 snowSection(float3 q, float3 dx, float3 dy, float3 n)
{
    float3 axis = n * n;
    axis *= axis;
    axis /= max(.001, axis.x + axis.y + axis.z);
    float2 x = axis.x * snowSlope(q.zy, dx.zy, dy.zy);
    float2 y = axis.y * snowSlope(q.xz, dx.xz, dy.xz);
    float2 z = axis.z * snowSlope(q.xy, dx.xy, dy.xy);
    return float3(y.x + z.x, x.y + z.y, x.x + y.y);
}

// The depth beside a wall matters as much as the depth on the wall.
// Look across 16 cm of the stored displacement. x is the fraction of
// deep powder, y is the slope at this scale. Both survive a preset
// change and disappear naturally as the cavity fills.
float2 powderProfile(float2 p, float depth)
{
    if (depth <= .018)
        return 0.;
    const float2 tap = float2(.081, 0.);
    float4 bed = -float4(memoryAt(p - tap).x, memoryAt(p + tap).x,
                         memoryAt(p - tap.yx).x, memoryAt(p + tap.yx).x);
    float cavity = max(depth, max(max(bed.x, bed.y), max(bed.z, bed.w)));
    float2 gradient = (bed.xz - bed.yw) / (2. * tap.x);
    float deep = smoothstep(.231, .35, cavity) * smoothstep(.018, .155, depth);
    return float2(deep, 1. - rsqrt(1. + dot(gradient, gradient)));
}

// Estimate irradiance at the mouth, before the lip was cut. A distant
// drift can shade the whole opening even away from the trees. The broad
// cone is for diffuse entry only. cutShadow still resolves the actual rim.
float mouthSun(float3 mouth, float depth)
{
    float visible = treeShadow(mouth, .115 + .54 * depth);
    if (visible == 0.)
        return 0.;
    float t = .16;
    [unroll] for (int j = 0; j < 9; ++j)
    {
        float3 q = mouth + t * sun();
        float width = .036 + .032 * t;
        visible = min(visible, smoothstep(-width, width, q.y - untouched(q.xz) + .032));
        t *= 1.65;
    }
    return visible;
}

// Transport light into the cut. Only the sky, snow and sun belong here.
// Opaque contacts (boots, ball) attenuate the result separately.
float3 hollowLight(float3 pos, float3 n, float3 fineN, float3 bounceNormal, uint2 pixel,
                   float skyView, float meanSky, float depth, float trench, float loose, float2 powder)
{
    float2 p = pos.xz;
    float2 uv = nearUV(p);
    float2 tap = float2(.031 / FIELD_SIZE, 0.);
    float4 transfer = cavityLight.SampleLevel(linearClamp, uv, 0) * .32;
    transfer += (cavityLight.SampleLevel(linearClamp, uv + tap, 0)
               + cavityLight.SampleLevel(linearClamp, uv - tap, 0)
               + cavityLight.SampleLevel(linearClamp, uv + tap.yx, 0)
               + cavityLight.SampleLevel(linearClamp, uv - tap.yx, 0)) * .17;
    float3 window = normalize(float3(transfer.z * 3., 1., transfer.w * 3.));
    float windowCos = saturate(dot(normalize(lerp(bounceNormal, n, .7)), window));
    // Incoming light at the top of a trench spreads across the cut.
    // Reduce the directional component when the caster covers the mouth.
    float3 mouth = float3(p.x, max(pos.y, untouched(p)), p.y);
    float clearing = mouthSun(mouth, depth);
    float available = characterShadow(mouth, pixel) * pastBall(mouth);
    float entry = clearing * lerp(.28 + .21 * trench, 1., available);
    float3 bank = surfaceNormal(p, .035);
    float slope = 1. - saturate(lerp(bank.y, n.y, .23));
    float aperture = smoothstep(.12, .75, skyView);
    // The projected sky term already includes light returned by
    // neighbouring snow. Opening the cut to the sun must not increase
    // this sky contribution a second time.
    float broad = lerp(slope, powder.y, .80 * powder.x);
    float sheltered = 1. - meanSky;
    float valley = smoothstep(.018, .32, depth);
    float sky = transfer.x * (.861 + .087 * meanSky + .069 * windowCos);
    sky *= 1. - (.096 * valley + .092 * skyLight.a) * sheltered;

    // Only the visible sunlit faces supply reflected sunlight. A thin
    // crest can also transmit light near the opening. Bound the return
    // relative to the local skylight, especially at a low sun angle.
    float sunHeight = saturate(sun().y);
    float rim = .022 * broad * aperture * entry * exp(-depth * 17.) * min(.4, sunHeight);
    float incoming = .245 * transfer.y * lerp(.5, 1., available) + rim;
    float3 bounce = sunColor() * float3(.68, .87, 1.03) * incoming;
    float energy = lum(bounce) / max(.0001, lum(ambient()));
    float limit = .059 + .176 * smoothstep(.08, .55, sunHeight) + .13 * skyLight.a;
    float3 wash = lerp(bounce, ambient() * energy, .59) * (limit / (limit + energy));
    float surface = dot(fineN - n, window);
    // A friable ledge shades the little pocket immediately below.
    // Centre-surround sky visibility measures the contact scale.
    float crease = clamp(skyView - meanSky, -.21, .22);
    float crown = clamp(n.y - bank.y, -.54, .55);
    float reliefLight = 1. + .41 * crease + (.083 + .034 * loose) * crown;
    reliefLight += (.098 + .022 * skyLight.a) * surface * loose;
    float3 scattered = ambient() * sky + wash;
    if (powder.x == 0.)
        return scattered * reliefLight;

    // Deep powder scatters light over a broader patch than the exposed
    // crust. Preserve the same illumination through the transition.
    float softRelief = 1. + .251 * crease + .068 * crown + (.052 + .018 * skyLight.a) * surface * loose;
    // At boot depth the sky is a narrow strip. Small ridges face
    // different parts of that strip even when both walls are in shade.
    float valleyFloor = smoothstep(.23, .373, depth) * (1. - .81 * broad);
    float3 slot = normalize(window + float3(.42, 0., .51) + .30 * sun());
    float local = dot(n - bank, slot);
    // The top of a broken shelf faces the opening. Its underside only
    // sees the opposite wall. Keep that small change in indirect light.
    float shelf = smoothstep(.018, .078, depth) * smoothstep(.28, .18, depth) * broad;
    softRelief *= 1. + shelf * clamp(.21 * (n.y - bank.y), -.145, .134);
    float contour = .57 * crease + .195 * local + .073 * crown;
    softRelief *= 1. + valleyFloor * clamp(contour, -.23, .28);
    return scattered * lerp(reliefLight, softRelief, powder.x);
}

// The packed floor, loose material, and airborne fragments share a single
// snow BRDF. Only the local frame and the visibility above the bank differ.
float4 snowMaterial(float3 pos, float3 n, uint2 pixel, float3 grainPosition,
                    float exposed, float seated, float radius, float2 p)
{
    float3 toEye = eye() - pos;
    float d = length(toEye);
    float3 v = toEye / d;
    float border = farBorder(p);
    float4 memory = memoryAt(p);
    float4 cache = lighting.SampleLevel(linearClamp, nearUV(p), 0);
    float4 edges = cache;
    if (layer(SCATTER) > .01)
    {
        float2 h = float2(field.y * 2.35, 0);
        edges =
            (lighting.SampleLevel(linearClamp, nearUV(p) + h, 0) + lighting.SampleLevel(linearClamp, nearUV(p) - h, 0)
             + lighting.SampleLevel(linearClamp, nearUV(p) + h.yx, 0)
             + lighting.SampleLevel(linearClamp, nearUV(p) - h.yx, 0))
            * .25;
    }
    float3 l = sun();
    float toward = pow(saturate(dot(-v, l)), 4);
    float open = lerp(cache.r, 1, border);
    float occlusion = lerp(cache.b, 1, border);
    occlusion = lerp(occlusion, 1, .52 * exposed);
    memory.g *= 1. - exposed;
    // A dusting can slide far beyond the crest. Its final millimetres
    // should retain the grain of the snow showing through underneath.
    float coat = smoothstep(.001, .046, abs(memory.r) + .018 * (1. - saturate(n.y)));
    memory.b *= lerp(.13, 1., coat);
    float clods = saturate(memory.z + abs(memory.r) * 4.3 + exposed);
    float2 powder = powderProfile(p, -memory.x);
    float incline = smoothstep(.96, .53, n.y);
    float cut = smoothstep(.001, .039, -memory.r);
    float opened = smoothstep(.03, .47, memory.b);
    float disturbed = max(max(cut, opened * (.68 + .32 * incline)), exposed);
    float packing = saturate(memory.y * (1. - .94 * incline) * (1. - .49 * opened));
    // Use the compression stored at this contact, not the current
    // snow profile. Switching mantles must not relight old prints.
    float hard = smoothstep(.85, .946, memory.g) * smoothstep(.073, .031, -memory.r);
    float soft = 1. - hard * packing * (1. - .94 * opened);
    float loose = 1. - .86 * packing;
    // Distort only the two broad lobes, at metre scale. A repeated
    // knot or dimple otherwise reads as a tiled stain in grazing light.
    float2 drift = float2(noise(turn(p) * .68 - 4.7), noise(p * .51 + 7.3));
    float2 coord = p * .50 + .108 * drift;
    float2 secondary = turn(p) * .287 + 3.17 - .066 * drift.yx;
    float2 small = turn(turn(p)) * 1.89 + float2(.41, .78) * pos.y * (1 - saturate(n.y)) * (1 - disturbed);
    float grain = layerAt(GRAIN, p) * smoothstep(24, 7, d);
    float2 first = snowTangent.Sample(anisoWrap, coord).rg * 2 - 1;
    float2 crossGrain = snowTangent.Sample(anisoWrap, secondary).rg * 2 - 1;
    float2 minute = snowTangent.Sample(anisoWrap, small).rg * 2 - 1;
    float3 albedo = snowAlbedo.Sample(anisoWrap, coord).rgb;
    float relief = snowRelief.Sample(anisoWrap, secondary).r;
    float pits = snowRelief.Sample(anisoWrap, small).r;
    float2 lumps = float2(noise(p * 37 + 19), noise(turn(p) * 41));
    float face = max(exposed, smoothstep(.91, .24, n.y) * clods);
    float2 grainUV = (p + float2(.21, 1) * pos.y) * 233.;
    float2 facets = float2(noise(grainUV), noise(turn(grainUV) * 1.62));
    // Suppress high-frequency aliasing on slopes and in the far field.
    float pixelArea = length(cross(ddx(pos), ddy(pos)));
    float resolved = rsqrt(1. + pixelArea * 188000.);
    float micrograin = noise(grainUV * 3.14 + 13.);
    float2 sunward = normalize(l.xz);
    float hill = snowRelief.Sample(anisoWrap, coord).r;
    float lee = snowRelief.Sample(anisoWrap, coord + sunward * .012).r;
    float ridge = hill - lee;
    float shadeGrain = saturate(.58 + ridge * 3.8 + .49 * (pits - .56));
    float abrasion = saturate(packing * .9);
    float macro = smoothstep(1.46, .52, d);
    float broken = saturate((.54 + .74 * coat) * memory.z + .42 * clods + .82 * macro);
    float2 tilt = (first * .36 + mul(float2x2(.8, -.6, .6, .8), crossGrain) * .38 + minute * .46) * (.64 + .86 * broken)
                  * (1 - .58 * abrasion);
    tilt += (.007 + .146 * clods) * lumps + .096 * facets * resolved;
    float3 bump = float3(tilt.x, 0, tilt.y);
    float3 dx = ddx(grainPosition), dy = ddy(grainPosition);
    float pores = 1.;
    float sparkle = 0.;
    if (disturbed > .001)
    {
        float3 q = grainPosition;
        float3 scan = snowSection(q * 1.13, dx * 1.13, dy * 1.13, n);
        // Fractures, fragile aggregates and individual ice grains. The
        // small bands disappear as the projected area of a pixel grows.
        // A shear breaks at different depths inside the snow. Turn the
        // low octave off the world axes and soften only the convex plates.
        const float3x3 axis = float3x3(0, .8, .6, -.8, .36, -.48, -.6, -.48, .64);
        float4 plate = crumbsGradient(mul(axis, q) * 19.87);
        float4 flakes = crumbsGradient(q * 43. + 5.37);
        float4 grains = crumbsGradient(mul(axis, q) * 129. - 17.31);
        float4 dust = crumbsGradient(q * 348. + 93.17);
        float4 stars = crumbsGradient(q * 613. + 6.13);
        float coverage = rsqrt(1. + 19040. * pixelArea);
        float level = plate.w + .32 * flakes.w + .13 * grains.w * coverage;
        float ledge = smoothstep(-.06, .48, level);
        float edge = 4. * ledge * (1. - ledge);
        float3 fault = mul(plate.xyz, axis) + .66 * flakes.xyz;
        float4 tuft = tufts(q);
        float4 fleck = aggregates(mul(axis, q) * 28.71 - 72.33);
        float section = crumbs(q * float3(6.7, 8.2, 6.7) + 71.);
        float group = .34 + .66 * smoothstep(-.46, .22, section + .43 * plate.w);
        float3 cluster = (.42 * tuft.xyz + .29 * mul(fleck.xyz, axis)) * group + .021 * fault;
        float3 grainN = normalize(n - (cluster - n * dot(n, cluster)));
        float3 scatterAxis = normalize(float3(l.x * .66, 1., l.z * .66));
        float facetShade = dot(grainN - n, scatterAxis);
        float crumbled = clinging(memory) * smoothstep(13., 5., d) * (.58 + .42 * loose) * (1. - .53 * exposed);
        crumbled *= memory.a * (.38 + .62 * incline);
        pores += crumbled * ((.19 - .075 * powder.x) * clamp(facetShade, -.23, .46)
                              + group * .065 * (tuft.w + .58 * fleck.w - .13));
        float3 shell = .57 * scan - .21 * flakes.xyz - .19 * mul(grains.xyz, axis) * coverage;

        float breach = loose * (.36 + .64 * incline) * coverage * (.19 + .81 * smoothstep(-.24, .33, section));
        shell *= .41 + .59 * loose;
        shell -= (.32 - .177 * powder.x) * fault * (edge + .08) * breach;
        shell -= .135 * dust.xyz * resolved;
        shell -= .76 * cluster * crumbled;
        bump = lerp(bump, shell, disturbed);
        micrograin = lerp(micrograin, stars.w, disturbed);
        shadeGrain = lerp(shadeGrain, .58 + .23 * grains.w * coverage + .19 * dust.w * resolved, disturbed);
        pores += (.34 + .66 * loose) * (.019 * flakes.w + .096 * grains.w * coverage) * (1. - .31 * powder.x);
        pores += (1. - .68 * powder.x) * breach * (.105 * (ledge - .22) - .015 * edge);
        pores += (1. + .077 * powder.x) * resolved * (.144 * dust.w + .128 * stars.w);
        float3 facet = normalize(n - .83 * dust.xyz + .45 * mul(grains.xyz, axis));
        float catchLight = saturate(dot(facet, normalize(v + float3(0, 1, 0))));
        sparkle = smoothstep(.962, 1., catchLight) * smoothstep(.03, .59, stars.w + .34 * dust.w);
        sparkle *= (1. + 1.4 * powder.x) * resolved * (.42 + .58 * ledge) * disturbed * (.32 + .68 * soft);
    }
    float3 fineN = normalize(n + (bump - n * dot(n, bump)) * grain);
    // Most of the light in pristine snow has scattered several times.
    // Preserve the crystal scale while filling in the broad dark pores.
    float contrast = .16 + .76 * broken;
    float coarseness = 1 + grain * contrast * (.21 * (relief - .56) + .21 * (pits - .56) + clods * .086 * lumps.x);
    float pitting = coarseness * lerp(1, clamp(.36 + lum(albedo) * .986, .84, 1.16), grain * contrast);
    float speck = (.068 * facets.x + .055 * facets.y + .123 * micrograin) * (.79 + .3 * macro);
    pitting *=
        1
        + grain * (resolved * speck * (1 + clods * .66) + .18 * contrast * (shadeGrain - .58) + .092 * clods * lumps.y);
    pitting = lerp(pitting, 1. + grain * (pores - 1.), disturbed);
    float trees = lerp(cache.a, edges.a, .45);
    if (border > 0.)
        trees = lerp(trees, treeShadow(pos, .106) * outerLight(pos), border);
    float shade = trees * pastBall(pos) * characterShadow(pos, pixel) * fragmentLight(pos + n * (.004 * exposed));
    float3 delta = ball.xyz - pos;
    float nearBall = max(ball.w, length(delta));
    float contactVisibility = 1 - .91 * square(ball.w / nearBall) * saturate(.64 + .79 * dot(n, delta / nearBall));
    contactVisibility *= 1 - .54 * exp(-16 * (nearBall - ball.w));
    if (walker.w > .5)
    {
        float stepDist = min(length(walkFeet.xy - p), length(walkFeet.zw - p));
        contactVisibility *= 1 - .52 * exp(-square(stepDist / .166) - 8 * (walker.w - 1));
    }
    occlusion *= contactVisibility;
    // Multiple bounces in hollows preferentially retain blue. A thin rim can
    // transmit the sun from below even where the shaded normal faces away.
    float sss = layerAt(SCATTER, p) * (1 - border);
    float walls = max(smoothstep(.001, .019, -memory.r), smoothstep(.045, .32, memory.b));
    // Resolve the terminator on the sun-facing wall. The other bank
    // receives mainly transmitted light, which already has a soft edge.
    float incidence = dot(n, l);
    float trace = walls * soft * smoothstep(14., 7., d) * smoothstep(-.16, .43, incidence);
    trace *= smoothstep(.081, .004, memory.r) * seated;
    float diffuse = 0.;
    if (trace > .001 || exposed > 0.)
    {
        float2 shadow = cutShadow(pos);
        // Keep the crushed skirt in partial shade at the contact.
        float protrusion = exposed * (1. - .24 * seated * shadow.x);
        open = lerp(open, shadow.x, lerp(protrusion, 1., trace));
        float3 broad = surfaceNormal(p, .028);
        diffuse = saturate(dot(normalize(n + broad), l)) * shadow.y;
    }
    float direct = saturate(dot(fineN, l)) * open * lerp(1., .53 + .815 * shadeGrain, grain * (.46 + .54 * broken));
    float spread = lerp(lerp(cache.g, edges.g, .46), direct, exposed * .72);
    spread = lerp(spread, diffuse, trace * (1. - .67 * smoothstep(-.024, .065, memory.r)));
    // A dense, lit face loses some of its peak to diffuse scattering.
    float diffusion = 1. - .53 * saturate(incidence) * trace * sss;
    direct *= diffusion;
    spread *= diffusion;
    float3 through = spread * lerp(float3(.55, .82, 1.35), 1, saturate(open * 2));
    float3 irradiance = lerp(direct.xxx, through, sss * float3(.40, .47, .54));
    float3 ao = occlusion / (1 - float3(.37, .54, .73) * (1 - occlusion));
    // A surface turned away from the sun still sees a directional patch
    // of bright skylight at the horizon. Tight troughs receive less of it.
    float3 bounceNormal = normalize(lerp(n, fineN, lerp(.22 + .59 * broken, .68, disturbed)));
    float3 indirect = ambient() * ao * lerp(.38, 1.0, saturate(bounceNormal.y * .77 + .23));
    indirect *= .889 + (.18 + .19 * broken * trees) * saturate(dot(bounceNormal, l) * .82 + .36);
    indirect += ambient() * .114 * ao * saturate(1 - v.y) * saturate(fineN.y);
    indirect += sunColor() * (.005 * trees) * (1 - saturate(fineN.y));
    // Snow turned up along the lip sees a similar sky to the uncut
    // surface. Keep changes in the local horizon and boot shadows.
    float softBank = max(cut, max(opened, exposed)) * soft;
    float3 shoulderN = normalize(lerp(bounceNormal, n, .66));
    float bankSky = .796 + .122 * edges.b + .092 * saturate(shoulderN.y);
    bankSky += .165 * dot(shoulderN.xz, l.xz) + .32 * (cache.b - edges.b);
    // In full shade the diffuse sky at the edge should be continuous
    // with the sky entering the cavity. Keep the small contact shadows,
    // but do not paint the sun onto a wall behind an opaque tree.
    float beam = shade * saturate(lerp(cache.r, edges.r, .69));
    float shelter = 1. - smoothstep(.022, .58, beam);
    float diffuseBank = .849 + .090 * edges.b + .032 * saturate(shoulderN.y)
                      + .022 * dot(shoulderN.xz, l.xz) + .103 * (cache.b - edges.b);
    bankSky = lerp(bankSky, diffuseBank, shelter);
    float bankWeight = max(softBank, smoothstep(.025, .48, memory.a) * soft * shelter);
    indirect = lerp(indirect, ambient() * bankSky * contactVisibility, bankWeight * sss * (.88 + .10 * shelter));
    // The local horizon already accounts for the bank hiding the sky.
    // Apply boot and ball contact separately, so a black sole never acts
    // like a bright reflector. Filter over a short diffusion length.
    float trench = smoothstep(.018, .105, -memory.r);
    float excavation = smoothstep(.002, .025, -memory.r) * (1. - .86 * packing * (1. - trench)) * seated * soft;
    if (sss * excavation > .001)
    {
        float3 received = hollowLight(pos, n, fineN, bounceNormal, pixel, cache.b, edges.b, max(0., -memory.r),
                                      trench, loose, powder);
        // Indirect light wraps around small grains. In the absence of a
        // beam, lose energy gradually with the depth of the opening.
        float depth = smoothstep(.0, .292, -memory.r);
        float diffuseWall = .870 + .088 * edges.b - .109 * depth + .18 * (cache.b - edges.b) + .044 * saturate(shoulderN.y);
        received = lerp(received, ambient() * diffuseWall, shelter * .43);
        indirect = lerp(indirect, received * contactVisibility, excavation * sss);
    }
    // A protruding piece sees the opening from above its supporting
    // wall. Transfer the change in projected sky area onto the same
    // irradiance as the wall, with a soft shadow around the lower skirt.
    if (exposed * seated > 0.)
    {
        float3 bank = surfaceNormal(p, .027);
        float3 skyDir = normalize(float3(.36 * l.x, 1., .36 * l.z));
        float projection = dot(n - bank, skyDir);
        float roll = clamp(.367 * projection, -.278, .247);
        indirect *= 1. + exposed * roll - .23 * exposed * (1. - exposed);
    }
    // A clump in flight receives light from the snow below as well
    // as the sky. In backlight the thin edges transmit more than the core.
    if (seated == 0.)
    {
        float chord = 2. * radius * saturate(dot(n, v));
        float transmission = exp(-chord * 24.) * (.019 + .046 * toward);
        float sky = .91 + .19 * saturate(n.y);
        float beam = open * pastBall(pos) * treeShadow(pos, .10) * characterShadow(pos, pixel);
        indirect = lerp(indirect, ambient() * sky * contactVisibility, .68 * sss);
        indirect += sunColor() * float3(.82, .93, 1.16) * (transmission * sss * beam);
    }
    float3 halfway = normalize(v + l);
    float nDotH = saturate(dot(fineN, halfway));
    float shininess = lerp(69., 167., abrasion);
    float sheen = pow(nDotH, shininess) * (.076 + .112 * abrasion);
    sheen += smoothstep(.59, .91, micrograin) * (.086 + .22 * toward) * saturate(fineN.y) * resolved;
    sheen *= 1. - .76 * face;
    float3 color = indirect + sunColor() * (irradiance * (1.05 + 1.18 * toward) + sheen * open * grain) * shade;
    pitting = lerp(pitting, 1., .47 * shelter * disturbed * sss);
    sparkle *= 1. - .55 * shelter * sss;
    color *= pitting * (1 - (.041 + .037 * (1. - soft)) * packing);
    color += ambient() * sparkle * layerAt(GLINTS, p) * contactVisibility * (2.24 - 2. * skyLight.a);
    float speed = weather.x * layer(STREAM);
    if (speed > .6)
    {
        float2 moving = p - windAxis * weather.z;
        float2 uvWind = float2(dot(windAxis, moving), dot(float2(-windAxis.y, windAxis.x), moving));
        float veil = smoothstep(.05, .78, fbm(uvWind * float2(.42, 6.1) + .52 * noise(p * 1.73)));
        float strength = veil * smoothstep(.6, 5, speed) * saturate(.16 / (.08 + v.y)) * .25;
        color = lerp(color, ambient() * 1.1 + sunColor() * (.093 + .29 * toward) * shade * open, strength);
    }
    if (revealRing.w >= 0)
    {
        float rad = distance(p, revealRing.xy);
        float ramp = max(fwidth(rad) * 1.3, .001);
        float ringLine = 1 - smoothstep(.35, 1.25, abs(rad - revealRing.z) / ramp);
        color += ringLine * float3(2.4, 2.7, 3.2);
        if (revealRing.w == SKYLIGHT)
            color = lerp(lum(color).xxx, color, layerAt(SKYLIGHT, p));
    }
    return float4(mist(color, pos), 1);
}
