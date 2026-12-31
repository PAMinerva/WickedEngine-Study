#include "Snow.h"
#include "../../Editor/ModelImporter.h"

namespace snow
{
using namespace wi::input;
using namespace wi::scene;
using namespace wi::ecs;

void Camera::aim(Vec from, Vec to, float degrees)
{
    look = to;
    Vec delta = to - from;
    yaw = atan2f(delta.x, delta.z);
    pitch = atan2f(-delta.y, length(flat(delta)));
    distance = length(delta);
    fov = degrees * pi / 180;
}

void Camera::valley(float u)
{
    Vec origin = {-4.39f - 1.82f * u, 1.28f + .24f * u, 2.47f + 1.53f * u};
    Vec forward = dir(-.922f) + Vec(0, .176f + .098f * u, 0);
    aim(origin, origin + forward * 5.2f, 54.f);
}

bool Walker::load(Scene& scene)
{
    ImportModel_GLTF(SNOW_ASSETS "Explorer.glb", scene);
    auto find = [&](const std::string& name) {
        Entity e = scene.Entity_FindByName(name);
        if (e == INVALID_ENTITY)
            fprintf(stderr, "Missing node in Explorer.glb: %s\n", name.c_str());
        return e;
    };
    root = find("Explorer.glb");
    torso = find("Torso");
    head = find("Head");
    for (int i = 0; i < 2; ++i)
    {
        std::string side = i ? ".R" : ".L";
        thigh[i] = find("Thigh" + side);
        shin[i] = find("Shin" + side);
        boot[i] = find("Boot" + side);
        arm[i] = find("Arm" + side);
        sleeve[i] = find("Sleeve" + side);
        if (!thigh[i] || !shin[i] || !boot[i] || !arm[i] || !sleeve[i])
            return false;
    }
    return root && torso && head;
}

void Walker::spawn(Simulation& s, Vec start, float heading)
{
    reach = {};
    position = s.sole(start) + Vec(0, .082f, 0);
    powder[0] = powder[1] = 0;
    clearance = 0;
    yaw = heading;
    phase = .25f;
    landingAge = 1;
    gait = speed = vertical = above = powderFlux = 0;
    velocity = {};
    grounded = true;
    for (int i = 0; i < 2; i++)
    {
        Vec p = position + dir(yaw + pi * .5f) * (i ? .11f : -.11f);
        const Vec offset = dir(yaw) * .036f;
        feet[i] = planted[i] = s.foot(p + offset, yaw, i == 0, .86f) - offset;
    }
}

size_t Walker::shake(const Simulation& s)
{
    auto grip = s.handhold(position);
    if (reach.age >= .92f && s.canShake(grip.tree))
    {
        Vec offset = grip.point - position;
        float angle = std::remainder(atan2f(offset.x, offset.z) - yaw, tau);
        reach = {grip, 0, angle};
    }
    return grip.tree;
}

void Walker::update(Scene& scene, Simulation& s, float dt, Vec motion, bool jump)
{
    powderFlux = 0;
    if (!active)
        return;
    Vec old = position;
    const float deep = s.deep();
    float previousSpeed = speed;
    motion = motion * (1 - deep * .37f);
    velocity = mix(velocity, motion, 1 - expf(-dt * (12.5f - 3.4f * deep)));
    Vec priorToe = dir(yaw) * .036f;
    if (length(motion) > .02f)
    {
        float turn = std::remainder(atan2f(motion.x, motion.z) - yaw, tau);
        yaw += turn * (1 - expf(-dt * 15.3f));
    }
    Vec ahead = dir(yaw), right = dir(yaw + pi * .5f), up{0, 1, 0};
    position = position + velocity * dt;
    for (size_t i = 0; i < s.ground.trees.size(); ++i)
    {
        auto& tree = s.ground.trees[i];
        Vec offset = flat(position) - Vec(tree.x, 0, tree.z);
        if (length(offset) < .434f)
        {
            position = position + unit(offset) * (.434f - length(offset));
            if (length(velocity) > 1.65f)
                s.unload(i);
        }
    }
    position.x = std::clamp(position.x, -7.95f, 7.95f);
    position.z = std::clamp(position.z, -7.95f, 7.95f);
    float supported = s.sole(position).y + .082f;
    position.y = mix(old.y, supported, 1 - expf(-dt * 26.f));
    float distance = length(flat(position - old));
    speed = distance / std::max(.0001f, dt);
    bool wasStriding = gait > .25f;
    gait = mix(gait, sat(speed / (1.26f - .378f * deep)), 1 - expf(-dt * 14));
    float sprint = smooth(1.9f, 3.8f, speed);
    // Walking has a short double-support interval. Only a run has both
    // feet in flight. Yielding powder prolongs the weight-bearing phase.
    float stance = .582f + .026f * deep - .197f * sprint;
    float oldStance = .582f + .026f * deep - .197f * smooth(1.9f, 3.8f, previousSpeed);
    bool landed = false;
    if (jump && grounded)
    {
        vertical = 4.65f - deep * .41f;
        grounded = false;
    }
    if (!grounded)
    {
        vertical -= 12.6f * dt;
        above += vertical * dt + old.y - position.y;
        if (above <= 0)
        {
            above = vertical = 0;
            grounded = landed = true;
        }
    }
    if (speed > .03f || !grounded || landed)
        s.brushBranches(position + up * (above + .37f), 1.12f, .255f, std::max(speed, std::abs(vertical)));
    landingAge = landed ? 0 : landingAge + dt;
    float compression = sinf(pi * sat(landingAge / .285f)) * expf(-landingAge * 2.7f);
    float airborne = smooth(.018f, .54f, above);
    float stride = .58f + .35f * sprint - deep * .112f;
    // The last centimetres of velocity smoothing aren't another step.
    // Once the boots plant, let the broken snow finish falling on its own.
    if (grounded && deep > .03f && (speed > .083f || landed))
    {
        // The weight-bearing leg alternates. Move the swept centre with
        // it, preserving a continuous envelope between successive strides.
        const float sway = .025f * gait;
        Vec end = position - up * .008f + right * (sway * cosf((phase + distance / (2 * stride)) * tau));
        Vec start = landed ? end + up * .34f : old - up * .008f + right * (sway * cosf(phase * tau));
        float fresh = s.plow(start, end, Simulation::strideRadius + .016f * sprint);
        powderFlux = fresh / std::max(dt, .00001f);
        if (powderFlux > .08f)
        {
            s.powderTime = std::max(s.powderTime, 1.25f);
            s.powderCentre = s.ground.point(end.x, end.z);
        }
    }
    float before = phase;
    if (grounded)
        phase += distance / (2 * stride);
    if (gait < .006f && grounded)
    {
        phase = .25f;
        before = phase;
    }
    float bob = -cosf(phase * tau * 2) * .025f * gait + .003f * sinf(s.time * 2.7f);
    Vec hips = position + up * (.819f + bob + above - .029f * gait - .032f * sprint - .114f * compression)
               + right * (.018f * cosf(phase * tau) * gait);
    float lean = .043f + (.11f + .068f * deep) * gait + .117f * sprint + .17f * compression + .094f * airborne;
    // The mitten reaches the selected twig first. Do not trigger a
    // remote shower if the player walks away during the wind-up.
    float grasp = 0, twist = 0;
    if (reach.age < .92f)
    {
        float oldAge = reach.age;
        reach.age += dt;
        grasp = smooth(.017f, .316f, reach.age) * (1 - smooth(.46f, .91f, reach.age));
        if (oldAge < .31f && reach.age >= .31f && grounded
            && length(reach.grip.point - (position + up * 1.32f)) < .83f && s.handhold(position).tree == reach.grip.tree)
            s.unload(reach.grip.tree, reach.grip.branch);
        twist = std::clamp(reach.angle * .51f, -.91f, .91f) * grasp;
        lean += .106f * grasp;
    }
    auto joint = [&](Entity e, Vec pos, float pitch, float roll = 0, float twist = 0, float sy = 1) {
        auto& transform = *scene.transforms.GetComponent(e);
        transform.translation_local = pos;
        XMStoreFloat4(&transform.rotation_local, XMQuaternionRotationRollPitchYaw(pitch, yaw + twist, roll));
        transform.scale_local = {1, sy, 1};
        transform.SetDirty();
    };
    float swing = cosf(phase * tau) * gait * (1 - .82f * airborne);
    joint(torso, hips, lean, .041f * swing, -.115f * swing + twist);
    joint(head, hips + up * (.722f - .044f * sprint) + ahead * (.025f + .677f * lean), .087f, .011f * swing,
          .05f * sinf(s.time * 1.52f) + 1.56f * twist);
    // Keep a planted foot in world space. Only the swinging leg predicts a
    // target. The two-bone knee solution follows both the sole and the hip.
    for (int i = 0; i < 2; ++i)
    {
        float sign = i ? 1.f : -1.f;
        float cycle = phase + i * .5f;
        float t = cycle - floorf(cycle);
        float flight = sat((t - stance) / (1 - stance));
        bool contact = floorf(cycle) > floorf(before + i * .5f);
        const Vec last = feet[i];
        Vec home = position + right * (sign * (.108f + .015f * deep));
        Vec offset = ahead * .036f;
        float heading = yaw + sign * .066f;
        if (grounded && !landed && gait > .25f && floorf(cycle - stance) > floorf(before + i * .5f - oldStance))
            s.release(planted[i], heading, i == 0, previousSpeed);
        Vec lead = home + ahead * (stride * (stance + .057f * sprint) * gait);
        if (!grounded)
        {
            feet[i] = home + ahead * (sign * .261f * airborne) + up * (above + airborne * (i ? .229f : .083f) - .082f);
        }
        else
        {
            const bool planting = gait <= .25f && deep > .03f;
            if (flight > 0 && !planting)
            {
                // Predict the next foothold from cadence. Both ends of
                // the trajectory have zero horizontal velocity on contact.
                Vec target = lead + ahead * ((1 - flight) * (2 - 2 * stance) * stride * gait);
                Vec p = mix(planted[i], target, smooth(0, 1, flight));
                float lift = sinf(pi * flight) * (.11f + .105f * s.softness() + .145f * sprint + .086f * deep) * gait;
                p.y = s.sole(p).y + lift;
                feet[i] = p;
            }
            if ((contact && !planting) || landed)
            {
                Vec p = landed ? home : lead;
                feet[i] = planted[i] = s.foot(p + offset, heading, !i, landed ? 1.54f : 1 + .16f * sprint) - offset;
            }
            if (gait <= .25f)
            {
                if (wasStriding && length(flat(home - feet[i])) > .092f)
                    s.foot(home + offset, heading, !i, .87f);
                // Ease into the final plant. The toe reaches the front
                // of the print while the surrounding powder gives way.
                float rate = 12 - 7.5f * deep * smooth(.06f, .24f, gait);
                feet[i] = mix(feet[i], s.sole(home + offset) - offset, 1 - expf(-rate * dt));
                planted[i] = feet[i];
            }
        }
        // Adhering snow follows each limb out of the trail. The leading
        // foot picks up a higher dusting at speed. It sheds gradually when
        // lifted clear or after stepping onto a packed section.
        float buried = std::max(0.f, s.ground.height(feet[i]) - feet[i].y);
        float pickup = buried * (1.24f + .47f * gait + .13f * sprint) * s.softness();
        float cover = std::min(.68f, pickup * s.layers[DEFORM]);
        powder[i] = std::max(0.f, powder[i] - dt * (.009f + .005f * gait + .029f * airborne));
        if (cover > powder[i])
            powder[i] = mix(powder[i], cover, 1 - expf(-dt * (1.53f + 4.77f * gait)));
        Vec hip = hips + right * (.107f * sign);
        // A trailing boot can still shear the bank while the hips have
        // stopped. Use the actual settling motion and ignore idle breathing.
        Vec from = last + priorToe, to = feet[i] + offset;
        const bool shifting = length(to - from) > .022f * dt;
        if (deep > .03f && (grounded || above < .4f) && (shifting || speed > .083f || !grounded || landed))
        {
            int before = s.count;
            s.plow(from, to, .126f, true);
            if (s.count != before && grounded && shifting && (gait <= .25f || landed))
                s.scuff(from, to, i);
        }
        XMFLOAT2 slope = s.soleSlope(feet[i] + offset, heading);
        float tilt = (1.f - airborne) * (1.f - sinf(pi * flight) * gait);
        float roll = atanf(slope.x) * tilt;
        float pitch = .32f * sinf(tau * flight) * gait + .27f * airborne - atanf(slope.y) * tilt;
        Vec ankle = feet[i] + up * (.103f - .036f * slope.y * tilt);
        Vec v = ankle - hip;
        Vec bend = unit(ahead - unit(v) * dot(ahead, unit(v)));
        float halfLen = length(v) * .5f;
        Vec knee = (hip + ankle) * .5f + bend * sqrtf(std::max(.0007f, .403f * .403f - halfLen * halfLen));
        auto segment = [&](Entity e, Vec a, Vec b) {
            Vec diff = b - a;
            float facing = atan2f(-dot(diff, ahead), -diff.y);
            joint(e, a, facing, asinf(std::clamp(dot(unit(diff), right), -.68f, .68f)), 0, length(diff) / .393f);
        };
        segment(thigh[i], hip, knee);
        segment(shin[i], knee, ankle);
        joint(boot[i], ankle, pitch, roll, sign * .066f);
        float armAngle = -(.355f + .26f * sprint) * swing * sign + .11f + .27f * gait - .44f * airborne;
        float side = sign * (.127f + .57f * airborne + .08f * compression + .013f * sinf(s.time * 2.46f));
        Vec shoulder = hips + up * .506f + right * (.205f * sign) + ahead * (.506f * lean + .024f * sign * swing);
        if (grasp > 0)
        {
            shoulder = hips + up * .506f + dir(yaw + twist + pi * .5f) * (.205f * sign)
                       + dir(yaw + twist) * (.506f * lean + .024f * sign * swing);
            if ((reach.angle < 0) == (i == 0))
            {
                // Solve the bent arm at the contact, then blend it
                // with the normal swing. Distances are in the glTF rig.
                constexpr float upper = .276f, lower = .362f;
                Vec target = reach.grip.point;
                target.y -= .094f * smooth(.293f, .42f, reach.age);
                Vec v = target - shoulder;
                Vec axis = unit(v);
                float span = std::clamp(length(v), .149f, upper + lower - .004f);
                float along = .5f * (span + (upper * upper - lower * lower) / span);
                Vec bend = dir(yaw + twist + sign * pi * .5f) * .38f - up - dir(yaw + twist) * .3f;
                Vec reachElbow = axis * along + unit(bend - axis * dot(bend, axis)) * sqrtf(sq(upper) - sq(along));
                Vec rest = (up * -cosf(armAngle) - ahead * sinf(armAngle)) * cosf(side) + right * sinf(side);
                float lowerPitch = armAngle - .365f - .526f * gait - .31f * sprint;
                Vec wrist = (up * -cosf(lowerPitch) - ahead * sinf(lowerPitch)) * cosf(side * .4f)
                            + right * sinf(side * .4f);
                auto point = [&](Entity e, Vec anchor, Vec direction) {
                    Vec ray = unit(direction);
                    joint(e, anchor, atan2f(-dot(ray, ahead), -ray.y), asinf(std::clamp(dot(ray, right), -1.f, 1.f)));
                    return ray;
                };
                Vec armDir = point(arm[i], shoulder, mix(rest, reachElbow / upper, grasp));
                point(sleeve[i], shoulder + armDir * upper, mix(wrist, (axis * span - reachElbow) / lower, grasp));
                continue;
            }
        }
        joint(arm[i], shoulder, armAngle, side);
        Vec elbow = shoulder - up * (.276f * cosf(armAngle) * cosf(side)) - ahead * (.276f * sinf(armAngle))
                    + right * (.276f * sinf(side));
        joint(sleeve[i], elbow, armAngle - .365f - .526f * gait - .31f * sprint, side * .4f);
    }
    Vec delta = flat(s.pos - position);
    if (length(delta) < .535f && s.pos.y < position.y + 1.12f && above < .38f && speed > .45f)
        s.velocity = unit(delta) * 3.2f + velocity * .94f + up * 2.35f;
}

void SnowPath::Load()
{
    wi::renderer::SetTemporalAAEnabled(false);
    setOcclusionCullingEnabled(false);
    setOutlineEnabled(false);
    setMotionBlurEnabled(false);
    setDepthOfFieldEnabled(false);
    setBloomEnabled(false);
    setReflectionsEnabled(false);
    setLensFlareEnabled(false);
    setLightShaftsEnabled(false);
    setMeshBlendEnabled(false);
    camera->CreatePerspective(float(GetPhysicalWidth()), float(GetPhysicalHeight()), .015f, 620, .84f);
    sim.ground.bake();
    if (options.compact)
        snow.resolution = 1024;
    if (!snow.init(sim) || !walker.load(*scene) || !native.create(*scene, sim.ground))
    {
        failed = true;
        return;
    }
    sun = scene->Entity_CreateLight("Alpine sun", {}, {1, 1, 1}, 1, 60, LightComponent::DIRECTIONAL);
    auto& l = *scene->lights.GetComponent(sun);
    l.cascade_distances = {7, 19, 46};
    l.radius = .006f;
    scene->weathers.Create(CreateEntity());
    sim.nativeOnly = options.native;
    sim.snowType = options.type;
    feetView = options.feet;
    sim.setLight(options.light, true);
    if (options.snowfall >= 0)
        sim.fall = options.snowfall;
    if (options.wind >= 0)
        sim.wind = options.wind;
    sim.clear();
    sim.launch();
    nextDrop = throwInterval;
    if (options.shot == 3)
        sim.put(sim.ground.point(-2.2f, 1.3f) + Vec(0, .27f, 0));
    selectShot(options.shot);
    walk(options.walk, options.route);
    if (options.shot == 5 && !options.walk)
        trail();
    hud = options.showUI || (!options.hidden && !options.frames);
    help = options.showHelp;
    if (options.tree)
        throwAtTree();
    if (options.drop)
        drop();
    slow = options.slow;
    if (options.tour && !help)
        tourMode(true);
    wi::RenderPath3D::Load();
}

void SnowPath::walk(bool value, Route mode)
{
    cancelGesture();
    walker.active = value;
    route = value ? mode : Route::manual;
    routeTime = 0;
    bool shade = route == Route::shade;
    bool branches = route == Route::boughs;
    bool comparing = branches || shade || route == Route::stroll || route == Route::orbit;
    if (comparing)
    {
        sim.clear(true);
        previousClick = -100;
    }
    for (size_t i = 0; i < scene->objects.GetCount(); ++i)
    {
        if (scene->objects.GetEntity(i) == native.surface)
            continue;
        scene->objects[i].SetRenderable(value);
        scene->objects[i].SetCastShadow(value);
    }
    scene->lights.GetComponent(sun)->SetCastShadow(value);
    if (value)
    {
        loop = followLaunch = false;
        if (branches)
        {
            hint = 9;
            walker.spawn(sim, {3.45f, 0, 3.45f}, .54f);
            view.yaw = 1.07f;
        }
        else
        {
            walker.spawn(sim, shade ? Vec{1.90f, 0, -3.76f} : Vec{.53f, 0, -1.85f}, shade ? -.18f : -.62f);
            view.yaw = shade ? -.55f : (comparing ? -.75f : walker.yaw);
        }
        walkCamera(feetView);
        Vec rest = comparing ? sim.ground.point(-3.1f, -.34f) : sim.ground.point(-1.6f, 1.08f);
        sim.put(rest + Vec(0, .22f, 0));
    }
}

void SnowPath::walkCamera(bool detail)
{
    feetView = detail;
    bool branches = route == Route::boughs;
    view.distance = branches ? (detail ? 2.43f : 2.95f) : (detail ? 2.27f : 3.57f);
    view.pitch = detail ? .326f : .253f;
    view.fov = detail ? .753f : .852f;
    view.look = followTarget();
}

float SnowPath::boughStop() const
{
    return .32f + 3.06f / (1.58f * (1 - sim.deep() * .37f));
}

Vec SnowPath::followTarget() const
{
    Vec centre = walker.position + Vec(0, walker.above * .49f, 0);
    Vec right = dir(view.yaw + pi * .5f);
    if (route == Route::boughs)
    {
        float arc = smooth(-.29f, 1.18f, routeTime - boughStop());
        return centre + Vec(0, .915f + .38f * arc, 0) + right * (.04f - .585f * arc);
    }
    return centre + Vec(0, feetView ? .36f + .12f * sim.deep() : .82f, 0) + right * (feetView ? .157f : .225f);
}

void SnowPath::selectShot(int n)
{
    shot = n;
    followLaunch = false;
    if (n == 3)
        loop = false;
    switch (n)
    {
        case 0:
            view.aim({1.55f, .648f, -2.83f}, {-.42f, .852f, .35f}, 49);
            break;
        case 1:
            view.aim({.42f, 1.34f, -4.5f}, {.5f, 1.07f, 0}, 46);
            break;
        case 2:
            view.aim({.1f, 3.2f, -3.2f}, {0, 0, -.45f}, 44);
            break;
        case 3: {
            auto p = sim.ground.point(-.36f, -.79f);
            view.aim(p + Vec(.24f, .151f, -.36f), p + Vec(.045f, .017f, -.074f), 24);
            sim.foot(p, 1.03f, true);
            break;
        }
        case 4:
            view.valley(.84f);
            break;
        case 5: {
            Vec eye = dir(-.859f) * -4.92f + Vec(-.25f, 1.74f, -.29f);
            view.aim(eye, eye + dir(-.926f) * 5.25f - Vec(0, .808f, 0), 46);
            break;
        }
    }
}

void SnowPath::moveCamera(float dt)
{
    if ((loop || followLaunch) && shot == 0)
    {
        // Start at snow level during the impact. Ease up for a clear view
        // along the furrow while the last powder settles.
        float age = elapsed + throwInterval - nextDrop;
        float follow = smooth(1.13f, 4.1f, age) * (loop ? smooth(.0f, 2.5f, nextDrop - elapsed) : 1.f);
        Vec eye = mix(Vec(1.55f, .648f, -2.83f), Vec(3.77f, 2.01f, -3.28f), follow);
        Vec look = mix(Vec(-.42f, .852f, .35f), Vec(.26f, .935f, -.687f), follow);
        // Keep the sphere inside the framing even when it rolls farther
        // on a hard crust or the viewport is tall. Pan gently as it reaches
        // the safe area, then hand the camera back to the next launch.
        float fov = 49 - follow;
        Vec ray = sim.pos - eye;
        float range = std::max(.71f, length(ray));
        float halfY = tanf(fov * pi / 360);
        float halfX = halfY * camera->width / camera->height;
        auto reframe = [&](float angle, float halfSpan) {
            float limit = atanf(std::max(.012f, std::min(.653f * halfSpan, halfSpan - 1.53f * sim.radius / range)));
            float ease = std::min(.11f, limit);
            float excess = std::abs(angle) - limit;
            float correction = excess >= ease ? excess : sq(std::max(0.f, excess + ease)) / (4 * ease);
            return copysignf(correction, angle);
        };
        view.aim(eye, look, fov);
        float active = loop ? smooth(.0f, 1.52f, nextDrop - elapsed) : 1.f;
        float delta = std::remainder(atan2f(ray.x, ray.z) - view.yaw, tau);
        view.yaw += active * reframe(delta, halfX);
        float pitch = atan2f(-ray.y, dot(dir(view.yaw), ray));
        view.pitch += active * reframe(pitch - view.pitch, halfY);
        view.look =
            eye + dir(view.yaw) * (view.distance * cosf(view.pitch)) - Vec(0, view.distance * sinf(view.pitch), 0);
    }
    if (walker.active)
    {
        Vec next = followTarget();
        view.look = mix(view.look, next, 1 - expf(-dt * 14));
    }
    Vec eye = view.eye();
    if (walker.active)
    {
        // Keep the third-person camera in front of obstructing branches and
        // banks. Retract immediately and ease back out when the view clears.
        Vec axis = unit(eye - view.look);
        float allowed = view.distance;
        for (const auto& tree : sim.ground.trees)
        {
            Vec toTree = Vec(tree.x, 0, tree.z) - flat(view.look);
            float horizontal = length(flat(axis));
            if (horizontal < .03f)
                continue;
            float closest = dot(toTree, axis) / (horizontal * horizontal);
            if (closest < 0 || closest > allowed + tree.reach / horizontal)
                continue;
            float altitude = view.look.y + closest * axis.y - sim.ground.height(tree.x, tree.z);
            float radius = .17f + tree.reach * sat(1 - altitude / tree.height) * .82f;
            Vec miss = toTree - flat(axis) * closest;
            float chord = radius * radius - dot(miss, miss);
            if (chord > 0)
                allowed = std::min(allowed, closest - sqrtf(chord) / horizontal);
        }
        for (float t = .87f; t < allowed; t += .135f)
        {
            Vec p = view.look + axis * t;
            if (p.y < sim.ground.height(p) + .14f)
            {
                allowed = t - .135f;
                break;
            }
        }
        allowed = std::max(.86f, allowed);
        walker.clearance =
            walker.clearance <= 0 ? allowed : std::min(allowed, mix(walker.clearance, allowed, 1 - expf(-dt * 5.7f)));
        eye = view.look + axis * walker.clearance;
    }
    eye.y = std::max(eye.y, sim.ground.height(eye) + .085f);
    camera->Eye = eye;
    camera->At = unit(view.look - eye);
    camera->Up = {0, 1, 0};
    camera->fov = view.fov;
    camera->UpdateCamera();
    float closeUp = smooth(1.55f, .46f, view.distance);
    view.focus = mix(std::clamp(length(sim.pos - eye), 1.75f, 5.1f), view.distance, closeUp);
    view.aperture = mix(.00669f, .0057f, closeUp);
    if (walker.active)
    {
        view.aperture = .0036f;
        view.focus = length(view.look - eye);
    }
}

Vec SnowPath::strollMotion(float t)
{
    return t < 4.24f ? dir(-.83f + .204f * sinf(t * 1.72f)) * 1.47f : Vec{};
}

void SnowPath::Update(float dt)
{
    float realMs = dt * 1000;
    if (options.step > 0)
        dt = options.step;
    else
        dt = frames < 2 ? 1.f / 60 : std::clamp(dt, .00001f, .050f);
    if (frames)
    {
        sim.reset = false;
        sim.count = 0;
        sim.fragments.clear();
    }
    ++frames;
    caption -= dt;
    hint -= dt;
    frameMs = frames < 3 ? realMs : mix(frameMs, realMs, .074f);
    if (options.live())
        inputs(dt);
    if (tour)
        playTour(dt);
    // Keep input, the camera and the timeline responsive during slow motion.
    float cameraDt = dt;
    dt *= tour ? playbackRate : (slow ? .25f : 1.f);
    elapsed += dt;
    if (loop && elapsed > nextDrop - 1.6f && elapsed - dt <= nextDrop - 1.6f)
        sim.fresh = .88f;
    if (loop && elapsed > nextDrop)
    {
        restart(true);
    }
    sim.step(dt);
    if (walker.active)
    {
        Vec motion{};
        if (options.live() && !tour && !help)
        {
            motion = dir(view.yaw) * float(Down(BUTTON('W')) - Down(BUTTON('S')))
                     + dir(view.yaw + pi * .5f) * float(Down(BUTTON('D')) - Down(BUTTON('A')));
            motion = unit(motion) * ((Down(KEYBOARD_BUTTON_LSHIFT) || Down(KEYBOARD_BUTTON_RSHIFT)) ? 3.96f : 1.55f);
        }
        bool jump = options.live() && !help && Press(KEYBOARD_BUTTON_SPACE);
        if (tour)
        {
            motion = demoMotion;
            jump = demoJump;
        }
        else if (jump || length(motion) > 0)
            route = Route::manual;
        else if (route != Route::manual)
        {
            routeTime += dt;
            if (route == Route::jump)
            {
                motion = dir(-.61f + .64f * sinf(routeTime * 1.35f)) * 1.76f;
                jump = routeTime > 2 && routeTime - dt <= 2;
            }
            else if (route == Route::boughs)
            {
                // A normal walk on the edge of the canopy. Only contact
                // with a real twig triggers a release, as in free play.
                float progress = (routeTime - .32f) * 1.58f * (1 - sim.deep() * .37f);
                float heading = .54f - 1.23f * smooth(1.14f, 3.20f, progress);
                motion = progress > 0 && progress < 3.06f ? dir(heading) * 1.58f : Vec{};
                float rest = routeTime - boughStop();
                float arc = smooth(-.29f, 1.18f, rest);
                view.yaw = 1.07f + .61f * smooth(.12f, 3.06f, progress) + arc * 1.329f;
                view.pitch = mix(feetView ? .103f : .196f, .046f, arc);
                view.distance = mix(feetView ? 2.43f : 2.95f, feetView ? 2.99f : 3.74f, arc);
                if (options.shake && rest >= 1.28f && rest - dt < 1.28f)
                    walker.shake(sim);
            }
            else if (route == Route::shade)
            {
                // Cross a sunlit strip, bend under the trees, then look back
                // along the same wall once the loose powder has settled.
                float t = routeTime;
                float heading = -.18f + 1.46f * smooth(1.7f, 2.24f, t) - 1.96f * smooth(3.82f, 4.26f, t);
                motion = t < 6.35f ? dir(heading) * 1.55f : Vec{};
                float arc = smooth(5.85f, 9.9f, t);
                view.yaw = -.55f + 1.23f * smooth(.65f, 2.94f, t) - 1.15f * smooth(3.26f, 5.46f, t) + 1.53f * arc;
                view.pitch = (feetView ? .325f : .284f) + .108f * smooth(1.6f, 4.2f, t) + .192f * arc;
            }
            else
                motion = strollMotion(routeTime);
            if (route == Route::orbit && routeTime > 4.42f && routeTime - dt < 13.42f)
            {
                float u = smooth(4.42f, 13.42f, routeTime);
                view.yaw = -.75f - tau * u;
                view.pitch = (feetView ? .326f : .253f) + sinf(pi * u) * .248f;
            }
        }
        walker.update(*scene, sim, dt, motion, jump);
    }
    native.update(*scene, sim, walker);
    moveCamera(cameraDt);
    auto& weather = scene->weathers[0];
    weather.ambient = sim.light.sky * 1.47f;
    weather.horizon = sim.light.horizon;
    weather.zenith = sim.light.zenith;
    auto* l = scene->lights.GetComponent(sun);
    l->color = sim.light.sun;
    l->intensity = 1.07f;
    auto& tr = *scene->transforms.GetComponent(sun);
    XMStoreFloat4(&tr.rotation_local,
                  XMQuaternionRotationRollPitchYaw(pi * .5f - sim.light.elevation, sim.light.yaw, 0));
    tr.SetDirty();
    wi::RenderPath3D::Update(dt);
    snow.update(sim, *camera, dt, view.focus, view.aperture);
    if (sweepTime >= 0)
    {
        sweepTime += dt;
        if (sweepTime > 1.08f)
            sweepTime = -1;
        snow.fieldDirty = true;
        if (sweepIndex == COVER)
            snow.shadowDirty = true;
    }
    float radius = sweepTime < 0 ? 0 : sweepScale * (.026f * expm1f(6.95f * sweepTime));
    snow.frame.revealRing = {sweepPosition.x, sweepPosition.z, radius, sweepTime < 0 ? -1.f : float(sweepIndex)};
    snow.frame.walker = pack(walker.position, walker.active ? 1 + walker.above : 0);
    snow.frame.mantle.w = walker.gait;
    Vec heading = dir(walker.yaw);
    // Follow the boot that is clearing the surface, even on a slope or
    // partway through a stride. A planted or hidden hiker emits nothing.
    float flux = walker.active ? walker.powderFlux : 0;
    float leading = 0;
    if (flux > .08f)
    {
        Vec a = walker.feet[0], b = walker.feet[1];
        float lift = (b.y - sim.ground.height(b)) - (a.y - sim.ground.height(a));
        leading = std::clamp(dot(b - a, heading) * 1.5f + lift * 2.35f, -1.f, 1.f);
    }
    snow.frame.wading = {heading.x, heading.z, flux, leading};
    snow.frame.bootCover = {walker.powder[0], walker.powder[1], walker.feet[0].y, walker.feet[1].y};
    if (walker.active)
    {
        for (int i = 0; i < 2; ++i)
        {
            Entity joints[3] = {walker.boot[i], walker.shin[i], walker.thigh[i]};
            for (int j = 0; j < 3; ++j)
            {
                auto world = scene->transforms.GetComponent(joints[j])->GetWorldMatrix();
                XMStoreFloat4x4(&snow.frame.legSpace[i * 3 + j], XMMatrixInverse(nullptr, world));
            }
        }
    }
    snow.frame.walkFeet = {walker.feet[0].x, walker.feet[0].z, walker.feet[1].x, walker.feet[1].z};
}
} // namespace snow
