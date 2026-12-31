#include "common.hlsli"
RWTexture2D<float4> result : register(u0);

// Storage conversion can truncate on each write to an RGBA16F image.
// Round once to nearest here so slow settling does not erode the bank
// more at high frame rates, when each transfer is very small.
float4 roundedBed(float4 value)
{
    return f16tof32(f32tof16(value));
}

// The first float per vertex in Wicked's deformBuffer is the persistent
// vertical offset. Normal accumulators follow the complete array of offsets.
ByteAddressBuffer coarse : register(t11);

float nativeHeight(float2 p)
{
    float2 q = saturate(nearUV(p)) * NATIVE_CELLS;
    uint2 at = min(uint2(q), uint2(NATIVE_CELLS - 1, NATIVE_CELLS - 1));
    float2 f = q - at;
    const uint stride = NATIVE_CELLS + 1;
    uint address = 4 * (at.x + stride * at.y);
    float2 a = asfloat(coarse.Load2(address));
    float2 b = asfloat(coarse.Load2(address + 4 * stride));
    return lerp(lerp(a.x, a.y, f.x), lerp(b.x, b.y, f.x), f.y);
}

// Refine broad mesh deformation with swept contacts, packing, powder and age.
float sole(float2 q)
{
    // The soft sides cave in a little underneath the ankle. Blend the
    // heel and forefoot at the arch rather than pinching it to a point.
    float toe = length(float2(q.x - .005 * (1 - q.y * 6), max(0., abs(q.y - .071) - .036))) - .059;
    float heel = length(float2(q.x + .003, max(0., abs(q.y + .093) - .017))) - .051;
    float arch = max(abs(q.x) - .041, abs(q.y + .026) - .056);
    float gap = min(toe, heel);
    float blend = saturate(.5 + .5 * (arch - gap) / .026);
    return lerp(arch, gap, blend) - .026 * blend * (1 - blend);
}

// A leg stamp encodes -(3 + radius). The wider sweep between the
// shins compacts the floor and lifts the outer margins of the cut.
static const float shinLimit = .15;
static const float apronLimit = .448;

// A patch breaks along its own edge. Its centre determines when the
// moving contact reaches all its grains. The kernel is round in world space.
float liftPatches(float2 p, float2 ab, float2 start, float travel, float cohesion)
{
    float2 forward = ab / travel;
    float along = dot(p - start, forward);
    if (along < -.140 || along > travel + .257)
        return 0.;
    const float spacing = .132;
    float2 grid = turn(p) / spacing;
    int2 cell = int2(floor(grid + .5));
    float lifted = 0;
    [unroll] for (int x = -1; x <= 1; ++x)
    [unroll] for (int y = -1; y <= 1; ++y)
    {
        int2 id = cell + int2(x, y);
        float3 seed = rand3(id2(id) + 2917u);
        float2 offset = (float2(id) + .78 * (seed.xy - .5) - grid) * spacing;
        float contact = along + dot(offset, turn(forward)) - (.032 + .036 * seed.y);
        float2 pulse = smoothstep(-.032, .032, float2(contact, contact - travel));
        // A cohesive cap takes load first, then lifts as one patch.
        // Difference the cumulative response at the sweep endpoints.
        // Both profiles integrate to .4075 over squared radius.
        pulse = lerp(pulse, smoothstep(.14, .87, pulse), cohesion);
        float r2 = dot(offset, offset) / square(.089 + .056 * seed.z);
        float area = saturate(1. - r2);
        float powder = area * area * (1.89 - .89 * area);
        float cap = 1. - smoothstep(.155, .66, r2);
        lifted += (pulse.x - pulse.y) * lerp(powder, cap, cohesion) * (.42 + 1.16 * seed.x);
    }
    return lifted;
}

// A broken piece of the bank initially hangs above its final compacted
// height. Only the cell under pressure can lose support. No timer or
// velocity is copied from a neighbour, even on a steep face.
[[vk::image_format("r32ui")]] RWTexture2D<uint> yielding : register(u1);

float supportedFill(float2 p, float previous, float filled);

float2 subside(float2 held, float2 p, float target, float excavated, float planting)
{
    // Exact integration of a critically damped fall. A fresh cut starts
    // at rest. The two positive terms maintain y <= x, hence dx/dt <= 0.
    // Adjacent grains on the same small fragment let go together. Use
    // fixed material coordinates so a second stroke or a change of heading
    // cannot rewind the fall or propagate it along the bank.
    float fissure = noise(turn(p) * 13.4 + 17.12) + .41 * noise(p * 28.7);
    float piece = smoothstep(-.26, .24, fissure);
    float t = dt() * lerp(22., 37., piece);
    held = float2(held.x + t * held.y, held.y) * exp(-t);
    if (excavated > .00004 && walker.w > .5 && mantle.z > .03)
    {
        float2 delta = p - walker.xz;
        float reach = length(delta);
        float front = smoothstep(.032, .23, dot(delta, wading.xy));
        float wall = smoothstep(.095, .180, reach) * smoothstep(.398, .291, reach);
        float crust = 1. - bankSlip(p);
        float block = smoothstep(-.53, .42, noise(turn(p) * 7.1 + 8.7) + .38 * noise(p * 14.));
        float support = .69 + .18 * block + .13 * crust;
        float fraction = wall * support * smoothstep(.04, .63, mantle.z);
        float loss = excavated * fraction * (.91 + .09 * front);
        // On the last step a trailing boot can still be on its way
        // home when its sole is stamped. Keep the unoccupied part of
        // that imprint until the toe sweeps through it.
        float slack = (.078 + .061 * smoothstep(-.27, -.10, target)) * smoothstep(-.448, -.272, target);
        // A toe turning in the snow packs the bed immediately. Higher
        // along the face a thicker layer can lose support and crumble.
        if (mantle.w <= .25)
            slack = min(slack, .021 + .011 * block + .061 * smoothstep(-.32, -.066, target));
        loss = min(loss, max(0., slack - held.x));
        loss = max(loss, min(planting, excavated) * smoothstep(.1, .73, mantle.z));
        held += loss * float2(1. + .5 * t, 1.) * exp(-.5 * t);
    }
    if (held.x < .0004)
        return 0.;
    float h = supportedFill(p, target, target + held.x);
    return held * saturate((h - target) / held.x);
}

[numthreads(8,8,1)]
void pressCS(uint2 cell : SV_DispatchThreadID)
{
    float2 p = ((float2(cell) + .5) * field.y - .5) * FIELD_SIZE;
    if (stampInfo.z > .5)
    {
        yielding[cell] = 0;
        result[cell] = float4(nativeHeight(p), 0, 0, 0);
        return;
    }
    float4 mem = focus.w > .5 ? 0 : tracks[cell];
    uint bits = focus.w > .5 ? 0u : yielding[cell];
    float2 held = f16tof32(uint2(bits & 65535u, bits >> 16));
    float settled = mem.r - held.x;
    float base = untouched(p), h = base + settled;
    float excavated = 0., planting = 0.;
    bool brushing = false;
    for (uint i = 0; i < uint(stampInfo.x); ++i)
    {
        Stamp s = shapes[i];
        float radius = s.a.w;
        float rLeg = max(.0, -radius - 3.);
        float legReach = rLeg > shinLimit ? apronLimit : rLeg + .176;
        float reach = radius < -2.5 ? legReach : (radius < 0 ? .349 : radius * 2.67);
        float2 endpoint = radius < 0 && radius > -2.5 ? s.a.xz : s.b.xz;
        if (any(abs(p - (s.a.xz + endpoint) * .5) > abs(s.a.xz - endpoint) * .5 + reach))
            continue;
        float nativePush = nativeHeight(p);
        float firm = mantle.y;
        float friable = 1 - firm;
        // A hard patch breaks as a unit. The high-frequency grit is kept
        // small compared to the crack so the fractured edge reads in shade.
        float block = noise(p * 7.7 + 4.1) + .43 * noise(turn(p) * 14.);
        float facet = smoothstep(-.16, .174, block);
        float chip = noise(p * 29.) + .49 * noise(turn(p) * 58.2);
        float rough = clamp(.58 + .53 * facet + .34 * block + .31 * chip, .09, 1.86);
        if (radius < -2.5)
        {
            // Swept volume of a calf or a pair of legs in deep powder.
            // The common floor supports both boots below the loose sides.
            float2 ab = s.b.xz - s.a.xz;
            float travel2 = dot(ab, ab);
            float t = travel2 < 1e-8 ? 1. : saturate(dot(p - s.a.xz, ab) / travel2);
            float3 centre = lerp(s.a.xyz, s.b.xyz, t);
            float r = distance(p, centre.xz);
            // The buried leg clears the centre. Above it a weak patch
            // can peel back beyond the cut while a firm crust stays close.
            float shelf = noise(turn(p) * 3.2 + 4.7);
            float failure = .88 * shelf + .59 * noise(p * 4.64 + 16.) + .38 * block;
            float loose = smoothstep(-.55, .81, failure);
            float shear = smoothstep(shinLimit, .211, rLeg);
            float mouth = rLeg + .018 * shelf + .021 * block + .008 * (facet - .5) + .008 * chip;
            mouth += (.005 + .071 * shear) * (1.31 * loose - .82);
            mouth = min(mouth, rLeg + .049);
            float rise = max(0., base - centre.y);
            float lobe = 0.;
            float cohesion = 0.;
            if (rLeg > shinLimit)
            {
                cohesion = 1. - bankSlip(p);
                float release = smoothstep(.10, .35, rise);
                float bend = noise(p * 1.95 + 6.7) + .42 * shelf;
                float shape = noise(turn(p) * 4.2 + 219.) + .48 * noise(p * 11.1);
                lobe = smoothstep(-.4, .45, shape + .12 * block);
                float run = min(.130, .031 + .269 * rise) + .073 * bend + .091 * (loose - .46);
                float opening = clamp(rLeg + run + .008 * block - .026 * lobe, .257, .343);
                mouth = lerp(mouth, opening + .008 * block + .004 * chip, release);
            }
            float edge = r - mouth;
            if (edge < .013 && rise > .01)
            {
                // Round the base between the shins, open the cut upwards.
                // This contact never adds loose material under the soles.
                bool sharedCut = rLeg > shinLimit;
                float clear, cut;
                if (sharedCut)
                {
                    const float toe = .128;
                    float ramp = (sqrt(square(r) + square(toe)) - toe) / (sqrt(square(mouth) + square(toe)) - toe);
                    float u = saturate(ramp);
                    float underfoot = noise(turn(p) * 6.65 + 64.) + .54 * noise(p * 13.39 + 102.);
                    float floorY = centre.y - .024 + .035 * underfoot + .014 * block + .006 * chip;
                    float bowl = lerp(floorY, base + .026, u);
                    bowl += (.032 + .061 * lobe) * smoothstep(.714, .998, u);
                    float keep = centre.y + .006 + .61 * smoothstep(.066, .302, r);
                    keep += .028 * underfoot + .010 * block + .004 * chip;
                    float join = max(.035 - abs(keep - bowl), 0.);
                    cut = min(bowl, keep) - join * join / .14;
                    clear = 1. - u;
                }
                else
                {
                    float ridge = .013 * block + .009 * chip;
                    float floorY = centre.y + ridge + .045 * smoothstep(.33, 1., r / max(.028, mouth));
                    float under = min(floorY, base + nativePush * .56);
                    float span = min(mouth * .80, .061 + .259 * rise + .039 * (1 - facet));
                    float slope = saturate((.012 - edge) / (.012 + span));
                    clear = lerp(slope, smoothstep(0., 1., slope), .57);
                    cut = lerp(base + .016 * rough, under, clear);
                }
                // Follow a layer through the wall, so the shape at the lip
                // can differ from the shoulder exposed below it.
                float3 wall = float3(p, cut);
                float support = crumbs(wall * float3(7.6, 7.6, 5.9) + 32.);
                float fault = smoothstep(.08, .72, support - .47 * chip);
                float vein = crumbs(wall * 12.6 + 193.) + .37 * crumbs(wall * 28.);
                float shatter = crumbs(wall * float3(21., 21., 13.) + 7.3);
                float scales = smoothstep(-.17, .41, shatter + .37 * vein + .23 * chip);
                float friableWall = 0.;
                if (sharedCut)
                {
                    float tear = noise(p * 5.95 + 132.) - .38 * shelf + .25 * vein;
                    friableWall = smoothstep(-.40, .49, tear) * smoothstep(.84, .19, clear);
                    float incline = smoothstep(.05, .45, clear) * smoothstep(1., .48, clear);
                    cut += (.035 * vein + .043 * (scales - .53) + .038 * support) * incline;
                    cut += (.038 * fault - .062 * friableWall) * incline;
                    // A weak section tears out of the lip. A firmer one
                    // leaves a shoulder above the same undisturbed floor.
                    float shoulder = smoothstep(.01, .16, clear) * smoothstep(.61, .28, clear);
                    cut += .072 * (cohesion - .43) * shoulder;
                }
                else
                {
                    float shoulder = smoothstep(.0, .13, clear) * smoothstep(.56, .17, clear);
                    float lip = smoothstep(.008, .22, clear) * smoothstep(1., .63, clear);
                    cut += .062 * fault * shoulder * smoothstep(.08, .29, rise);
                    cut += (.043 * vein + .024 * support) * (4 * clear * (1. - clear));
                    cut += (.068 * (scales - .39) + .009 * chip) * lip;
                    cut += smoothstep(.22, .78, shatter + .41 * chip) * .023 * clear;
                }
                if (cut < h)
                {
                    excavated += h - cut;
                    h = cut;
                    float bond = (.44 + .16 * facet + .21 * clear) * (1. - .86 * friableWall);
                    mem.g = max(mem.g, bond);
                    mem.b = max(mem.b * .59, .24 + .42 * (1 - clear));
                }
            }
            // The toe and heel project beyond the calf. During a turn
            // on the spot the outer strip loses support before the sole
            // actually reaches it. Only a moving, planted boot stamps it.
            if (rLeg <= shinLimit && mantle.w <= .25 && walker.w == 1. && r < .232)
            {
                brushing = true;
                float2 offset = p - s.b.xz;
                float2 q = float2(dot(offset, float2(wading.y, -wading.x)), dot(offset, wading.xy));
                float edge = sole(q);
                float span = clamp(.047 + .016 * block + .009 * facet + .008 * chip, .029, .065);
                float rim = smoothstep(-.023, span, edge);
                float cut = lerp(s.b.y + .026, base + .018, rim);
                float loss = max(0., h - cut) * smoothstep(.10, .33, base - s.b.y);
                h -= loss;
                excavated += loss;
                mem.b = max(mem.b, saturate(loss * 9.));
            }
            if (rLeg > shinLimit && r < apronLimit && h > base - .12 && rise > .07 && travel2 > 1e-9)
            {
                float travel = sqrt(travel2);
                float load = saturate(s.b.w / (.066 * travel)) * smoothstep(.07, .19, rise);
                // A thin apron and a broken cap share a pressure footprint.
                // Integrate over this part of the stride only. The apron
                // rises in place with the edge and never travels outwards.
                float along = dot(p - s.a.xz, ab) / travel;
                float2 pulse = smoothstep(-.054, .063, float2(along, along - travel) - .037);
                float toe = min(apronLimit, mouth + .130 + .037 * lobe + .022 * shelf);
                float grade = smoothstep(toe, mouth - .013, r);
                float breakUp = smoothstep(-.47, .12, noise(turn(p) * 2.82 + 5.3) + .52 * shelf);
                float pad = (.0094 + .009 * lobe + .004 * shelf) * (pulse.x - pulse.y);
                float patches = liftPatches(p, ab, s.a.xz, travel, cohesion);
                float3 crust = float3(p.x, base, p.y);
                float grains = tufts(crust).w + .61 * aggregates(crust * 22.35 + 10.77).w;
                float cap = (.012 + .020 * lobe + .033 * grains + .005 * chip) * patches;
                float limit = (.015 + .008 * lobe + .005 * grains + .006 * cohesion) * grade;
                float available = smoothstep(-.120, -.036, h - base) * saturate(1. - .32 * mem.g);
                float push = (pad + cap * smoothstep(.135, -.021, edge)) * load * grade * (.58 + .61 * breakUp);
                float pile = max(0., limit - max(0., h - base)) * (1. - exp(-push / max(.0001, limit)));
                pile *= available;
                h += pile;
                mem.b += pile * 30.;
            }
        }
        else if (radius < 0.)
        {
            float c = cos(s.b.w), sn = sin(s.b.w);
            float2 q = p - s.a.xz;
            q = float2(c * q.x - sn * q.y, sn * q.x + c * q.y);
            float grade = dot(q, s.b.xz);
            if (radius < -1.5)
                q.x = -q.x;
            float edge = sole(q) + friable * (.0058 * chip + .005 * block - .0065);
            float fresh = s.b.y;
            float depth = max(0., base - s.a.y);
            // Side lugs, heel, two offset blocks and a chevron under the
            // ball of the foot. The hard crust keeps their negative relief.
            float treadWidth = smoothstep(.026, .039, abs(q.x));
            float groove = smoothstep(.03, .57, sin(q.y * 208 + abs(q.x) * 143));
            float lug = smoothstep(.09, .54, sin(q.y * 226 - .45));
            float tread = lerp(groove, lug, treadWidth);
            tread *= 1 - smoothstep(.013, .023, .017 - abs(q.x));
            tread += .34 * smoothstep(.024, .006, abs(q.y + .038));
            tread *= .0078 * smoothstep(.001, .012, -edge);
            float floorY = s.a.y + grade + tread + (.013 * q.y + .0021 * chip) * friable;
            float clumps = smoothstep(.012, .74, chip + .45 * noise(p * 18. + 13.));
            floorY += fresh * .014 * clumps * smoothstep(-.064, -.008, edge);
            float vertical = smoothstep(.002, -.012, edge);
            float before = h;
            // Deep snow also fails around the edges of a boot. Let the
            // loose sides of the footprint meet the sloping bank instead
            // of leaving a narrow blade between the sole and the wall.
            if (walker.w > .5 && mantle.z > .09 && edge > -.017 && edge < .115)
            {
                float toe = smoothstep(.034, .16, q.y);
                float width = .064 + .018 * toe + .016 * block + .009 * facet + .007 * chip;
                float rim = smoothstep(-.018, clamp(width, .044, .115), edge);
                float cut = lerp(floorY + .007, base + .009, rim);
                float give = max(0., h - cut) * smoothstep(.09, .66, mantle.z);
                h -= give;
                mem.b = max(mem.b, saturate(give * 6.));
            }
            if (edge < .003)
            {
                if (nativePush < 0)
                    h = min(h, max(floorY, base + nativePush * .71));
                float dig = max(0., h - floorY);
                h -= dig * vertical;
                mem.g = max(mem.g, vertical * saturate(.88 + .21 * firm));
                mem.b *= 1. - .86 * vertical;
            }
            excavated += before - h;
            if (mantle.w <= .25 && distance(s.a.xz, walker.xz) < .206)
                planting += before - h;
            if (edge > -.004 && edge < .17)
            {
                float front = smoothstep(.017, .16, q.y);
                float t = (edge + .004) / (.018 + .022 * front + .008 * facet);
                float pile = ((.012 + .008 * front) * fresh + .00065) * t * exp(1 - t) * rough;
                pile *= smoothstep(.154, .044, edge) * (1 + .21 * chip + .23 * noise(p * 96));
                pile *= lerp(1., .123, mantle.z) * min(1.75, depth / .094) * saturate(1. - .74 * mem.g);
                h += min(pile, max(0., base + .104 - h));
                mem.b += pile * 43.;
            }
        }
        else
        {
            float2 ab = s.b.xz - s.a.xz;
            float along = saturate(dot(p - s.a.xz, ab) / max(dot(ab, ab), 1.e-8));
            float3 centre = lerp(s.a.xyz, s.b.xyz, along);
            float r = distance(p, centre.xz);
            float depth = max(0., base - centre.y + radius);
            float mouth = sqrt(max(.00001, radius * radius - square(max(0., radius - depth))));
            float lip = smoothstep(.36, 1.04, r / max(.02, mouth));
            // Compress the floor of a rut. At the edges a stronger crust
            // shears off slabs, leaving islands of snow in the wake.
            float fracture = (.032 * block + .023 * (facet - .5) + .014 * chip) * friable;
            float radial = max(0., r + lip * fracture);
            float under = centre.y - sqrt(max(0., radius * radius - radial * radial));
            // Follow Wicked's displaced mesh where in contact. The analytic
            // swept sphere bounds the coarse contribution near its tangent.
            if (nativePush < 0.)
                under += .41 * clamp(base + nativePush - under, -.011, .018);
            float scour = (.0026 * chip + .0053 * block + .002 * noise(p * 67)) * friable;
            float scab = smoothstep(.033, .81, .78 * chip + noise(turn(p) * 18.1 + 4.7));
            under += scour + lip * (.015 * chip + .015 * (1. - facet) + .023 * scab) * friable;
            under += .009 * scab * friable;
            if (radial < radius && under < h)
            {
                mem.g = max(mem.g, (.45 + .47 * firm) * saturate((h - under) * 28));
                mem.b *= .62;
                h = under;
            }
            float t = (r - mouth * .98 + fracture * .74) / (.015 + (.21 + .21 * facet) * mouth);
            if (t > 0 && t < 4.6 && depth > .002)
            {
                float pile = t * exp(1 - t) * rough * s.b.w * (1 + .38 * saturate(nativePush * 32));
                float cap = min(.143, (.14 + .41 * rough) * depth);
                pile *= smoothstep(4.6, 2., t) * (1 - .51 * mem.g);
                pile = min(pile, max(0., base + cap - h));
                h += pile;
                mem.b += pile * 37.;
            }
        }
    }
    // A fin caught between two close, weight-bearing boots cannot
    // support a tall overhang. Its shoulders fall once, only while the
    // sole is moving. Leave a low, irregular saddle between the toes.
    if (brushing)
    {
        float2 spread = walkFeet.zw - walkFeet.xy;
        float2 local = p - (walkFeet.xy + walkFeet.zw) * .5 - wading.xy * .036;
        float lateral = abs(dot(local, float2(wading.y, -wading.x)));
        float along = abs(dot(local, wading.xy));
        float weak = smoothstep(.334, .251, length(spread)) * smoothstep(.16, .39, mantle.z);
        float centre = smoothstep(.133, .049, lateral);
        float reach = .197 + .017 * noise(turn(p) * 9.6 + 8.3);
        float bridge = weak * centre * smoothstep(reach, .095, along);
        float depth = max(0., base - max(bootCover.z, bootCover.w));
        float loss = max(0., h - base - .018 + .69 * depth * bridge) * smoothstep(.0, .13, bridge);
        excavated += loss;
        h -= loss;
        mem.b = max(mem.b, saturate(loss * 8.));
    }
    // Only a real change releases the bed. The swept bounding rectangle
    // can still cover it long after the foot has left this point.
    float target = clamp(h - base, -.55, .19);
    if (abs(target - settled) > .000012)
        mem.a = 1;
    if (bits != 0u || excavated > .00004)
    {
        held = subside(held, p, target, min(excavated, settled - target), planting);
        uint2 packed = f32tof16(held);
        yielding[cell] = packed.x | (packed.y << 16);
    }
    else if (focus.w > .5)
        yielding[cell] = 0;
    mem.r = target + held.x;
    mem.b = saturate(mem.b);
    result[cell] = roundedBed(mem);
}

// A thin mobile portion of the existing surface, on a half-resolution
// grid. x = thickness in metres, yz = velocity in m/s, w = the net change
// of bed height this frame. Settling stops motion, it never adds height.
Texture2D<float4> pressed : register(t6);
Texture2D<float4> mobile : register(t7);

[numthreads(8,8,1)]
void mobiliseCS(uint2 cell : SV_DispatchThreadID)
{
    float2 uv = (cell + .5) * (2. * field.y);
    float4 flow = bedMotion.y > .5 ? 0 : mobile[cell];
    float previous = focus.w > .5 ? 0 : tracks.SampleLevel(linearClamp, uv, 0).r;
    float4 bed = pressed.SampleLevel(linearClamp, uv, 0);
    // Material cut away by a new contact can no longer be carried out.
    flow.x = max(0., flow.x + min(0., bed.r - previous));
    flow.w = 0.;
    float fresh = bed.r - max(previous, 0.);
    if (fresh > .000002)
    {
        float2 p = (uv - .5) * FIELD_SIZE;
        float2 impulse = 0;
        float2 thrust = 0;
        float power = 0;
        // The nearest point of the sweep gives a radial thrust. A moving
        // contact carries some snow forwards, a landing fans it out.
        for (uint i = 0; i < uint(stampInfo.x); ++i)
        {
            Stamp s = shapes[i];
            float leg = -s.a.w - 3.;
            if (leg > shinLimit)
            {
                // Both boots compress the centre. Project that pressure
                // onto the shoulder at the edge of the shared cut.
                float2 stride = s.b.xz - s.a.xz;
                float travel = length(stride);
                if (travel > .00004 && s.b.w > 0.)
                {
                    float2 axis = stride / travel;
                    float2 side = float2(axis.y, -axis.x);
                    float lateral = dot(p - s.a.xz, side);
                    float along = dot(p - s.a.xz, axis);
                    float width = smoothstep(.201, .247, abs(lateral)) * smoothstep(.342, .289, abs(lateral));
                    float front = smoothstep(-.09, -.035, along) * smoothstep(.19, .093, along - travel);
                    thrust += side * (sign(lateral) * width * front * saturate(s.b.w / (.086 * travel)));
                }
                continue;
            }
            bool foot = s.a.w < 0 && s.a.w > -2.5;
            float2 ab = foot ? 0 : s.b.xz - s.a.xz;
            float u = saturate(dot(p - s.a.xz, ab) / max(1.e-9, dot(ab, ab)));
            float2 radial = p - s.a.xz - ab * u;
            float reach = foot ? .34 : s.a.w > 0 ? 2.67 * s.a.w : leg + .204;
            if (dot(radial, radial) >= square(reach))
                continue;
            if (leg > 0.)
            {
                float reachAlong = dot(radial, ab) / max(.001, length(ab));
                if (reachAlong < -.091 || reachAlong > .205)
                    continue;
            }
            float weight = foot ? s.b.y * .006 : s.b.w;
            float strength = foot ? .32 : s.a.w > 0 ? .42 + .18 * mantle.z : .72;
            // The broad shoulder is compressed in place. Only the inner
            // strip reached by a passing boot can slide across the bed.
            if (s.a.w < 0 && walker.w > .5 && mantle.z > .03)
            {
                float across = dot(p - walker.xz, float2(wading.y, -wading.x));
                strength *= smoothstep(.342, .289, abs(across));
            }
            float2 axis = ab / max(.002, length(ab));
            float2 outwards = radial / max(.001, length(radial));
            impulse += weight * strength * (outwards + .19 * axis);
            power += weight;
        }
        if (power > 0)
        {
            float slip = bankSlip(p);
            float2 v = impulse / power;
            // Only a passing shin can shear this bank outwards. Static
            // pressure between the feet must not produce two moving rails.
            float shear = saturate(dot(thrust, v) * 1.49);
            float strength = saturate(length(v));
            v = lerp(v, thrust * .92, .58 * shear);
            v += float2(-v.y, v.x) * (.49 * noise(p * 5.34 + 9.6));
            v *= (1.59 + 1.23 * slip) * (1. - mantle.y);
            v *= min(1., bedMotion.w / max(.001, length(v)));
            // Shear dislodges a larger share of the thinner lip. Keep
            // the same momentum limit and arrest distance.
            float portion = (.27 + .24 * slip) * strength + shear * (.40 + .32 * slip);
            portion = min(portion, .94);
            float released = fresh * portion * (1. - .69 * bed.g);
            flow.yz = (flow.yz * flow.x + v * released) / max(.000001, flow.x + released);
            flow.x += released;
        }
    }
    result[cell] = flow.x > .000001 ? roundedBed(flow) : 0;
}

// Conservative remap: the four fractions sent by a donor sum to one.
// A cell gathers only its own share. Carry momentum with that share, so
// converging fronts meet, slow down and deposit an irregular soft bank.
[numthreads(8,8,1)]
void driftCS(uint2 cell : SV_DispatchThreadID)
{
    float2 uv = (cell + .5) * (2. * field.y);
    float4 here = mobile[cell];
    float4 a = mobile.GatherRed(linearClamp, uv - field.y);
    float4 b = mobile.GatherRed(linearClamp, uv + field.y);
    float4 c = mobile.GatherRed(linearClamp, uv + float2(field.y, -field.y));
    float4 d = mobile.GatherRed(linearClamp, uv + float2(-field.y, field.y));
    if (!any(a + b + c + d))
    {
        result[cell] = here;
        return;
    }
    float stepTime = bedMotion.x;
    float3 carried = 0;
    float incoming = 0;
    [unroll] for (int j = -1; j <= 1; ++j)
    {
        [unroll] for (int i = -1; i <= 1; ++i)
        {
            int2 offset = int2(i, j);
            int2 q = int2(cell) + offset;
            // No flux through the outer edge, even if a ball bounces
            // against the limit of the interactive field.
            if (any(uint2(q) >= uint(field.x) / 2))
                continue;
            float3 donor = mobile.Load(int3(q, 0)).xyz;
            float2 travel = donor.yz * (stepTime / bedMotion.z);
            float2 delta = float2(offset) + clamp(travel, -float2(q), field.x * .5 - 1. - float2(q));
            float2 part = saturate(1. - abs(delta));
            float portion = donor.x * part.x * part.y;
            carried += float3(portion, portion * donor.yz);
            if (i != 0 || j != 0)
                incoming += portion;
        }
    }
    float change = here.w + carried.x - here.x;
    if (carried.x < .000002)
    {
        result[cell] = roundedBed(float4(0, 0, 0, change));
        return;
    }
    float4 bed = tracks.SampleLevel(linearClamp, uv, 0);
    float2 p = (uv - .5) * FIELD_SIZE;
    float2 slope = surfaceNormal(p, bedMotion.z * 1.65).xz;
    float weak = smoothstep(-.72, .76, noise(p * 6.7 + 4.13) + .52 * noise(turn(p) * 12.9));
    float mobility = (1. - bed.g) * smoothstep(-.046, .003, bed.x + change);
    // A sliding clump picks up a few loose surface grains. Only
    // their subsequent departure lowers that patch of undisturbed snow.
    float pickup = min(max(0., .011 - carried.x), incoming * (.031 + .052 * weak)) * mobility;
    float thickness = carried.x + pickup;
    float2 v = carried.yz / thickness;
    // Dry friction stops a packet in finite time. Once it sticks it
    // needs a new contact, even while the next stride is still in motion.
    float friction = 15. + 13. * (1. - weak) + 10. * (1. - mobility);
    v += slope * (stepTime * 2.);
    float speed = length(v);
    float decel = 25. + 10. * (1. - weak) + 3.4 * speed;
    v *= clamp(speed - stepTime * decel, 0., bedMotion.w) / max(.001, speed);
    float loose = thickness * exp(-stepTime * friction);
    if (dot(v, v) < .0625 || loose < .00002)
    {
        loose = 0;
        v = 0;
    }
    result[cell] = roundedBed(float4(loose, v, change));
}

// Rasterize each landing into the displacement field. The unit profile
// (1 - r^2)^2 integrates to pi/3 over the disk. Its height therefore falls
// with the square of the spread: a fast impact distributes the same volume
// over a wider patch, including when a coarse grid limits the minimum size.
struct Landing
{
    float4 clip : SV_Position;
    float2 local : TEXCOORD0;
    nointerpolation float depth : TEXCOORD1;
};

Landing landingVS(uint id : SV_VertexID, uint k : SV_InstanceID)
{
    const float2 corners[6] = {float2(-1, -1), float2(1, -1), float2(1, 1),
                               float2(-1, -1), float2(1, 1),  float2(-1, 1)};
    float4 clod = landings[k];
    float radius = clod.z;
    float spread = max(field.z * 1.75, radius * (1.84 + 1.18 * saturate(clod.w / 8.)));
    Landing o;
    o.local = corners[id];
    o.clip = float4((clod.xy + o.local * spread) * float2(2, -2) / FIELD_SIZE, .5, 1);
    // About one quarter of the clod leaves as dust or packs into the crust.
    o.depth = 3. * radius * square(radius / spread) * layer(DEFORM);
    return o;
}

float4 landingPS(Landing i) : SV_Target
{
    float core = 1 - dot(i.local, i.local);
    clip(core);
    float deposit = i.depth * square(core);
    return float4(deposit, 0, deposit * 28., 1.);
}

// Test the same midpoint and the same slope for both ends of a pair.
// The slope includes the original drift, but a steep and untouched bank
// must not collapse just because the edge of a stamp passed over it.
float slump(int2 cell, float2 p, float4 here)
{
    const int2 offsets[8] = {int2(1, 0), int2(-1, 0),  int2(0, 1),  int2(0, -1),
                             int2(1, 1), int2(-1, -1), int2(1, -1), int2(-1, 1)};
    float base = untouched(p);
    float gain = 0;
    [loop] for (int j = 0; j < 8; ++j)
    {
        int2 next = clamp(cell + offsets[j], 0, int(field.x) - 1);
        float4 other = tracks.Load(int3(next, 0));
        float drop = other.x - here.x;
        if (other.a <= .01 || abs(drop) < .00004)
            continue;
        float2 mid = ((float2(cell + next) + 1.) * (field.y * .5) - .5) * FIELD_SIZE;
        float pack = max(here.g, other.g);
        float loose = smoothstep(.16, .86, max(here.b, other.b)) * (1. - pack);
        float crust = smoothstep(-.55, .51, noise(mid * 5.2 + 11.) + .47 * noise(turn(mid) * 13.));
        float strength = lerp(.69, 1.49, crust) + .17 * noise(mid * 42);
        float slope = strength + (2.76 + 2.48 * mantle.z + 1.66 * mantle.y) * pack * pack;
        float contact = max(0., -min(here.r, other.r));
        float cohesive = smoothstep(-.56, .42, noise(mid * 14. + 1.3) + .53 * noise(turn(mid) * 38.));
        slope *= 1. + smoothstep(.012, .14, contact) * (cohesive - .41) * .88;
        float limit = lerp(slope, .68 + .18 * crust, loose);
        limit *= field.z * (j < 4 ? 1. : 1.414214);
        float stepHeight = untouched(p + offsets[j] * field.z) - base;
        float excess = abs(drop) + clamp(stepHeight * sign(drop), -limit, limit) - limit;
        // A newly rolled lip can spill over a moderate slope as well.
        // Round only the exposed powder, and stop as the bank consolidates.
        float roll = smoothstep(.001, .026, max(here.r, other.r)) * smoothstep(.48, 1., max(here.a, other.a));
        float spill = (.046 + .114 * mantle.z) * roll * (1. - pack) * abs(drop);
        gain += sign(drop) * max(spill, excess) * (j < 4 ? 1. : .655);
    }
    return gain * (.136 * (1. - exp(-dt() * 60.7)));
}

// A shallow deposit blankets the tiny asperities first. A directional
// fetch over several centimetres finds the protected side of a bank, even
// in the middle of a wide ball track. With no wind the kernel is symmetric.
float4 buryTrack(float4 mem, float2 p)
{
    float amount = field.w;
    float2 uv = nearUV(p);
    float wind = weather.x * layer(STREAM);
    float drift = wind / (.73 + wind);
    float2 upwind = windAxis * (.57 + drift) / FIELD_SIZE;
    float above = 0, lee = 0;
    float average = 0;
    [unroll] for (int j = 0; j < 8; ++j)
    {
        float a = PI_S * .25 * j;
        float2 offset = float2(cos(a), sin(a));
        float h = tracks.SampleLevel(linearClamp, uv + offset * (.024 / FIELD_SIZE), 0).x;
        average += h * .125;
        above += max(0., h - mem.x) * .125;
    }
    [unroll] for (int k = 1; k <= 5; ++k)
    {
        float distance = .013 * k + .009 * k * k;
        float h = tracks.SampleLevel(linearClamp, uv - upwind * distance, 0).x;
        lee = max(lee, h - mem.x - .056 * distance);
    }
    float valley = max(smoothstep(.0, .018, above), smoothstep(.001, .114, -mem.x) * .74);
    float shelter = lerp(valley, smoothstep(0., .079, lee), drift);
    float flakes = weather.y * layer(FLAKES);
    float transported = wind / max(.001, wind + flakes * 4.94 + weather.w * 500.);
    float deposition = lerp(.40 + .69 * valley, .136 + 1.13 * shelter, transported);
    float heterogeneity = 1. + .175 * noise(p * 4.3 + 32.) + .083 * noise(turn(p) * 11.6);
    float rise = amount * deposition * heterogeneity;
    float wear = amount * (.124 + .137 * drift + min(.57, 4.1 * max(0., mem.x)));
    mem.x = lerp(mem.x, average, min(.48, 1. - exp(-amount * (6.2 + 3.1 * drift))));
    mem.x = mem.x < 0 ? min(0., mem.x + rise) : max(0., mem.x - wear);
    // Burial hides loose grain long before the packed floor disappears.
    mem.yz = max(0., mem.yz - float2(7.5, 14.5) * (amount * .47 + rise * .53));
    if (abs(mem.x) < .00005 && mem.a <= .01)
        mem.xyz = 0;
    return mem;
}

// A planted boot or the ball displaces arriving snow, whether it slides
// down the bank or falls from the sky. Limit gain only: a swinging foot
// must not deepen its own mark. As soon as it lifts, filling can resume.
float supportedFill(float2 p, float previous, float filled)
{
    if (previous >= 0. || filled <= previous)
        return filled;
    float2 toBall = p - ball.xz;
    float chord = square(ball.w) - dot(toBall, toBall);
    if (chord > 0.)
        filled = min(filled, ball.y - sqrt(chord) - untouched(p));
    if (walker.w > .5)
    {
        [unroll] for (int k = 0; k < 2; ++k)
        {
            float2 foot = k == 0 ? walkFeet.xy : walkFeet.zw;
            if (maxAbs(foot - p) > .222)
                continue;
            float y = bootCover[k + 2];
            float2 local = mul(legSpace[k * 3], float4(p.x, y, p.y, 1.)).xz;
            local.y -= .036;
            local.x *= k == 0 ? -1. : 1.;
            float edge = sole(local);
            float cavity = (y - untouched(p)) * (1. - smoothstep(-.003, .019, edge));
            filled = min(filled, cavity);
        }
    }
    return max(previous, filled);
}

[numthreads(8,8,1)]
void settleCS(uint2 cell : SV_DispatchThreadID)
{
    float4 mem = tracks[cell];

    mem.xyz = clamp(mem.xyz, float3(-.55, 0, 0), float3(.19, 1, 1));
    float flux = bedMotion.x > 0. ? mobile.SampleLevel(linearClamp, (cell + .5) * field.y, 0).w : 0.;
    if (stampInfo.z > .5 || (abs(flux) < .0000001 && mem.a <= 0 && all(mem.rgb == 0)))
    {
        result[cell] = mem;
        return;
    }
    float2 p = ((float2(cell) + .5) * field.y - .5) * FIELD_SIZE;
    float previous = mem.x;
    if (mem.a > .01)
    {
        float fall = slump(cell, p, mem);
        mem.x = clamp(mem.x + fall, -.55, .19);
        mem.z = saturate(mem.z + abs(fall) * 85.);
    }
    // Apply transport after both ends of a slumping pair have used
    // the same pre-transport heights. A deposited film also wakes the bed.
    mem.r = clamp(mem.r + flux, -.55, .19);
    mem.b = saturate(mem.b + abs(flux) * 24.);
    if (abs(flux) > .000016)
        mem.a = max(mem.a, .34);
    mem.a = max(0., mem.a - dt() * 16.8);
    if (field.w > 0 && any(mem.rgb != 0))
        mem = buryTrack(mem, p);
    mem.x = supportedFill(p, previous, mem.x);
    result[cell] = roundedBed(mem);
}

float4 bedNeighbours(float2 uv, float radius)
{
    float2 stepUV = float2(radius / FIELD_SIZE, 0.);
    return float4(tracks.SampleLevel(linearClamp, uv + stepUV, 0).r,
                  tracks.SampleLevel(linearClamp, uv - stepUV, 0).r,
                  tracks.SampleLevel(linearClamp, uv + stepUV.yx, 0).r,
                  tracks.SampleLevel(linearClamp, uv - stepUV.yx, 0).r);
}

// Reconstruct the loose crust after contact, exclusively from the
// physical bed. Never advect these details or feed them back into the
// next step. Their position in the snow is independent of the camera.
[numthreads(8,8,1)]
void crumbleCS(uint2 cell : SV_DispatchThreadID)
{
    float4 mark = tracks[cell];
    float2 p = ((float2(cell) + .5) * field.y - .5) * FIELD_SIZE;
    float grain = layerAt(GRAIN, p);
    // The timer is only needed in the persistent bed. The surface stores
    // the local amount of broken powder in alpha for the material.
    float4 bed = float4(mark.rgb, 0.);
    if (stampInfo.z < .5 && grain > 0.)
    {
        float2 uv = (cell + .5) * field.y;
        float4 edge = bedNeighbours(uv, .055);
        float depth = -min(mark.x, min(min(edge.x, edge.y), min(edge.z, edge.w)));
        float cut = smoothstep(.075, .160, depth);
        float ridge = cut * smoothstep(-.153, -.027, mark.x);
        // A deposited grain can perch on a thin remnant just above
        // the cut. Round its tip even where the deep face is fading.
        float perched = smoothstep(.008, .034, mark.r) * smoothstep(.003, .055, depth);
        float rounding = max(cut, perched);
        bed.a = grain * rounding;
        if (bed.a > .001)
        {
            // Vary the contour of a steep cut across the grain. A vertical
            // displacement alone leaves an almost straight wall.
            float2 u = turn(p) * 7.72 + 37.53;
            float2 fracture = float2(noise(u), noise(u + 13.41)) +
                              .49 * float2(noise(p * 18.37), noise(p * 18.37 - 8.29));
            float2 offset = fracture * (.021 / max(1., length(fracture)));
            float4 side = tracks.SampleLevel(linearClamp, uv + offset / FIELD_SIZE, 0);
            float diff = side.r - mark.r;
            float blend = grain * cut * rsqrt(1. + 544. * diff * diff);
            bed.rgb = lerp(mark.rgb, side.rgb, blend);

            float top = smoothstep(-.156, -.038, mark.r);
            float3 q = float3(p.x, untouched(p) + mark.x * (1. - top), p.y);
            float group = .22 + .78 * smoothstep(-.47, .37, crumbs(q * float3(6.7, 8.2, 6.7) + 71.));
            // Round pockets of the lip inwards using the same near samples.
            float average = dot(edge, .25) - bed.x;
            float collapse = average * rsqrt(1. + 1100. * average * average) * cut;
            collapse *= (.18 + .51 * group) * (1. - .50 * top);
            // A thin fin is unsupported if both opposite neighbours
            // are lower. Round it down without planing a whole slope.
            float4 close = bedNeighbours(uv, .026);
            // Use the mean of each opposed pair. Picking just the higher
            // neighbour can cut a notch through the centre of a thin fin
            // and leave a spike on either side of it.
            float support = .5 * min(close.x + close.y, close.z + close.w);
            float tip = max(0., mark.r - support - .007);
            float fragile = smoothstep(.023, .087, tip);
            bed.r = lerp(bed.r, mark.r, .84 * fragile);
            collapse -= rounding * min(.064, tip * .68);
            float tuft = tufts(q).w;
            float fleck = aggregates(q * 22.35 + 10.77).w;
            float wall = clinging(mark) * (1. - .73 * top) * cut * group * (.039 * tuft + .024 * fleck);
            // The tread stays fine-grained. Most of the relief belongs
            // on the steeper sides and on the partly detached bank.
            float incline = smoothstep(.034, .16, max(abs(edge.x - edge.y), abs(edge.z - edge.w)));
            wall *= .21 + .79 * incline;
            float plate = smoothstep(-.16, .51, noise(turn(p) * 11.7 + 7.1) + .36 * noise(p * 25.));
            float lip = (.032 * plate + .072 * tuft + .045 * fleck - .001) * (.44 + .56 * group);
            lip *= 1. - smoothstep(.003, .026, tip);
            lip *= 1. - .60 * smoothstep(.021, .055, mark.r);
            // The very top crumbles instead of forming a second raised rim.
            lip *= 1. - (.76 - .40 * group) * smoothstep(.082, .156, depth) * smoothstep(-.075, .0, mark.r);
            // Broken grains are trapped between compressed steps. Sample the
            // untouched layer so their centres don't slide with a boot or
            // with the slow infill. They do not feed back into the next step.
            float floorMask = smoothstep(.239, .371, -mark.r) * (1. - .86 * incline);
            float fines = 0.;
            if (floorMask > .001)
            {
                float3 seed = float3(p.x, untouched(p), p.y);
                float pulp = noise(turn(p) * 11.59 + 13.41);
                float gather = smoothstep(-.59, .31, pulp + .28 * noise(p * 18.12));
                float chunk = tufts(seed + 13.74).w;
                float coarseGrain = aggregates(seed * 26.35 + 17.12).w;
                fines = (.061 * chunk + .045 * coarseGrain + .008 * pulp) * (.22 + .78 * gather);
                fines -= .004;
            }
            float shell = (wall + ridge * lip) * (1. - .84 * fragile) + floorMask * fines;
            float delta = bed.r - mark.r + grain * (collapse + shell);
            // Smoothly bound the surface correction to five centimetres.
            bed.r = mark.r + delta * rsqrt(1. + 400. * delta * delta);
            bed.b = saturate(bed.b + 24. * grain * max(0., shell));
        }
    }
    result[cell] = roundedBed(bed);
}

// A soft projected canopy shadow, prefiltered only when the light or
// surface changes. The Vogel disk avoids regularly spaced shadow bands.
float canopy(float3 p)
{
    float3 q = lightCoord(p);
    float sum = 0;
    [unroll] for (int i = 0; i < 32; ++i)
    {
        float a = i * 2.39996323;
        float2 offset = float2(cos(a), sin(a)) * sqrt((i + .5) / 32.) * float2(.00476, .00769);
        sum += smoothstep(-.00024, .00024, q.z - spruceDepth.SampleLevel(linearClamp, q.xy + offset, 0) + .00031);
    }
    return sum / 32.;
}

// Horizon and transmission cache. All of these tests live in snow space,
// independent of view direction and window resolution.
[numthreads(8,8,1)]
void lightCS(uint2 cell : SV_DispatchThreadID)
{
    float2 p = ((cell + .5) * field.y * 2 - .5) * FIELD_SIZE;
    float y = height(p);
    float open = 1, buried = 0, t = field.z * 1.1;
    float2 stepDir = normalize(sun().xz);
    float climb = sun().y / length(sun().xz);
    bool crossed = false;
    [loop] for (int i = 0; i < 36; i++)
    {
        float stepSize = max(field.z, t * .166);
        float obstacle = height(p + t * stepDir) - (y + t * climb);
        float width = .001 + .014 * t;
        open = min(open, 1 - smoothstep(-width, width, obstacle - .0008));
        if (obstacle < -.001)
            crossed = true;
        buried += stepSize * smoothstep(0, .006, obstacle) * (crossed ? 18. : 1.);
        t += stepSize;
    }
    float sky = 0;
    [unroll] for (int k = 0; k < 6; k++)
    {
        float a = k * 1.04719755;
        float2 d = float2(cos(a), sin(a));
        float steep = 0;
        [unroll] for (int j = 0; j < 4; j++)
        {
            float r = field.z * 2.15 * exp2(j * 1.47);
            steep = max(steep, (height(p + d * r) - y) / r);
        }
        sky += 1 - steep * rsqrt(1 + steep * steep);
    }
    // Only a convex, thin lip transmits much back light. A shadow cast
    // across flat powder is a penumbra, even at very low sun elevations.
    float3 normal = surfaceNormal(p, field.z * 1.61);
    float facing = saturate(dot(normal, sun()));
    float2 around = stepDir * .054;
    float convex = 2 * y - height(p + around) - height(p - around);
    float edge = smoothstep(.0012, .016, convex + .01 * (1 - saturate(normal.y)));
    float trans = (.017 + .231 * edge) * exp(-buried * 21.) * smoothstep(0, .009, buried);
    result[cell] = float4(open, facing * open + trans, sky / 6, canopy(float3(p.x, y, p.y)));
}

// Integral of 2 (n . w) cos(elevation) along one vertical arc, up to
// atan(slope). Subtracting two values gives the projected solid angle
// between successive horizons. The common constant cancels.
float projectedArc(float slope, float horizontal, float up)
{
    return horizontal * atan(slope) + slope * (horizontal + up * slope) / (1. + slope * slope);
}

// Sky and sun reflected by the *visible* banks of a cut. Gather in metres
// from the completed horizon map, including the side behind the camera.
// An undisturbed patch has no extra transport and needs no ray marching.
[numthreads(8,8,1)]
void bounceCS(uint2 cell : SV_DispatchThreadID)
{
    float2 p = ((cell + .5) * field.y * 2 - .5) * FIELD_SIZE;
    float4 mark = memoryAt(p);
    if (abs(mark.x) < .0005 && mark.z < .01)
    {
        result[cell] = float4(1, 0, 0, 0);
        return;
    }
    float y = untouched(p) + mark.x;
    float3 n = surfaceNormal(p, field.z * 1.64);
    float4 transport = 0;
    const int sectors = 12;
    [loop] for (int k = 0; k < sectors; ++k)
    {
        float a = (k + .33) * TAU / sectors;
        float2 dir = float2(cos(a), sin(a));
        float lateral = dot(n.xz, dir);
        float horizonSlope = -lateral / max(.001, n.y);
        float prev = projectedArc(horizonSlope, lateral, n.y);
        float r = field.z * (1.32 + .55 * frac(k * .618034));
        [loop] for (int j = 0; j < 9; ++j)
        {
            float2 q = p + dir * r;
            float top = height(q);
            float slope = (top - y - .0015) / r;
            if (slope > horizonSlope)
            {
                float arc = projectedArc(slope, lateral, n.y);
                float view = max(0., arc - prev);
                float4 source = lighting.SampleLevel(linearClamp, nearUV(q), 0);
                // The sky cache measures solid angle. Convert to projected
                // area, then sum a diffuse series for higher orders.
                float sky = source.b * (2. - source.b);
                float absorption = 1. - .89 * sky / (1. - .82 * (1. - sky));
                float reflected = source.g * source.a * pastBall(float3(q.x, top, q.y));
                transport += view * float4(absorption, reflected, dir * (3.4 * reflected - absorption));
                prev = arc;
                horizonSlope = slope;
            }
            r *= 1.67;
        }
    }
    transport /= sectors;
    result[cell] = float4(saturate(1. - transport.x), transport.yzw);
}

// A second persistent field, indexed in the ball's local spherical coordinates.
// Patches picked up on the underside rotate with the material. Movement sheds
// loose grains, while stationary upward-facing patches slowly collect snow.
RWTexture2D<float> nextCoat : register(u1);

[numthreads(8,8,1)]
void coatCS(uint2 id : SV_DispatchThreadID)
{
    float2 uv = (id + .5) / float2(512, 256);
    float lat = uv.y * PI_S, lon = (uv.x - .5) * TAU;
    float3 local = float3(sin(lat) * sin(lon), cos(lat), sin(lat) * cos(lon));
    float3 n = turnBall(local);
    float3 p = ball.xyz + ball.w * n;
    float amount = focus.z > .5 ? 0 : coating[id];
    float patches =
        saturate(.51 + .43 * fbm(local.xy * 5.4 + local.z * 7.9) + .32 * noise(local.zy * 29 + local.x * 17));
    float touch = smoothstep(-.02, .08, untouched(p.xz) - p.y) * layer(DEFORM);
    float pickup = touch * max(0., patches - .12) * max(0., .56 - amount) * 11.;
    float fresh = (weather.y * .03 + weather.w * .69) * smoothstep(.04, .98, n.y) * layer(FLAKES)
                  * (1 - smoothstep(.11, .38, motion.w));
    float shed = motion.w * (.096 + .125 * (1 - patches)) * (1 - touch);
    amount += dt() * (pickup + fresh * (.68 + .72 * patches) - shed);
    amount += saturate(wake.y * .215) * max(0., patches - .4) * .54 * smoothstep(.83, -.43, n.y);
    nextCoat[id] = saturate(amount);
}
