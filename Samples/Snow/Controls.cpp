#include "Snow.h"

namespace snow
{
using namespace wi::input;

void SnowPath::message(const std::string& text)
{
    notice = text;
    caption = 1.65f;
}

void SnowPath::cancelGesture()
{
    sim.held = false;
    gesture = Gesture::idle;
}

void SnowPath::restart(bool automatic)
{
    cancelGesture();
    sim.clear();
    previousClick = -100;
    nextLeft = false;
    if (walker.active)
    {
        walk(true, route);
        return;
    }
    loop = automatic;
    followLaunch = !tour && !automatic && shot == 0;
    if (shot == 3)
    {
        sim.put(sim.ground.point(-2.2f, 1.3f) + Vec(0, .27f, 0));
    }
    else
    {
        sim.launch();
        nextDrop = elapsed + throwInterval;
    }
}

void SnowPath::footprint(Vec p)
{
    Vec delta = flat(p - lastBoot);
    float d = length(delta);
    bool follow = elapsed - previousClick < 5 && d > .18f && d < 4.2f;
    int steps = follow ? std::max(1, int(roundf(d / .55f))) : 1;
    float heading = follow ? atan2f(delta.x, delta.z) : view.yaw;
    Vec side = dir(heading + pi * .5f);
    Vec lastCentre = sim.sole(lastBoot) + Vec(0, .073f, 0);
    for (int i = 1; i <= steps; i++)
    {
        Vec at = mix(lastBoot, p, float(i) / steps);
        if (follow && sim.deep() > .03f)
        {
            Vec centre = sim.sole(at) + Vec(0, .073f, 0);
            sim.plow(lastCentre, centre, Simulation::strideRadius);
            lastCentre = centre;
        }
        if (i < steps)
            at = at + side * (nextLeft ? -.095f : .095f);
        sim.foot(at, heading + (nextLeft ? -.121f : .121f), nextLeft);
        nextLeft = !nextLeft;
    }
    lastBoot = p;
    previousClick = elapsed;
}

void SnowPath::adjustWind(float delta)
{
    sim.wind = std::clamp(sim.wind + delta, 0.f, 12.f);
    char str[64];
    snprintf(str, sizeof(str), "Wind   %.1f m/s", sim.wind);
    message(str);
}

void SnowPath::setLayer(int index, bool on)
{
    if (index == REFILL && (!sim.enabled[DEFORM] || sim.nativeOnly))
        return;
    sim.enabled[index] = on;
    if (index == STREAM && on && sim.wind < 1)
        sim.wind = 4;
    message(std::string(layerNames[index]) + (on ? "   ON" : "   OFF"));
}

void SnowPath::pointer(float dt)
{
    const XMFLOAT4 p = GetPointer();
    float dx = p.x - lastPointer.x, dy = p.y - lastPointer.y;
    lastPointer = {p.x, p.y};
    bool left = Down(MOUSE_BUTTON_LEFT), right = Down(MOUSE_BUTTON_RIGHT);
    bool orbit = right || (left && (Down(KEYBOARD_BUTTON_LSHIFT) || Down(KEYBOARD_BUTTON_RSHIFT)));
    if (p.z != 0)
    {
        loop = followLaunch = false;
        view.distance = std::clamp(view.distance * expf(-.125f * p.z), walker.active ? 1.65f : .2f, 13.f);
    }
    if (gesture == Gesture::idle && !left && !right)
        return;
    auto ray = wi::renderer::GetPickRay(long(p.x), long(p.y), *this, *camera);
    Vec at{};
    bool hit = sim.ground.pick(ray.origin, ray.direction, at);
    float scale = 1.f / std::max(180.f, GetLogicalHeight());
    if (orbit && gesture != Gesture::orbit)
    {
        cancelGesture();
        loop = followLaunch = false;
        route = Route::manual;
        gesture = Gesture::orbit;
        return;
    }
    if (gesture == Gesture::orbit)
    {
        if (!orbit)
        {
            cancelGesture();
            return;
        }
        view.yaw += dx * scale * 2.7f;
        view.pitch = std::clamp(view.pitch + dy * scale * 2.25f, walker.active ? -.12f : -.36f, 1.51f);
        return;
    }
    if (gesture == Gesture::idle && Press(MOUSE_BUTTON_LEFT))
    {
        loop = followLaunch = false;
        route = Route::manual;
        click = {p.x, p.y};
        Vec ball = sim.pos - ray.origin;
        grabDepth = dot(ball, ray.direction);
        grabOffset = ball - ray.direction * grabDepth;
        if (grabDepth > 0 && length(grabOffset) < Simulation::radius * 1.12f)
        {
            gesture = Gesture::ball;
            sim.held = true;
            sim.goal = sim.pos;
            sim.velocity = throwSpeed = {};
        }
        else if (hit)
        {
            gesture = Gesture::draw;
            strokeStart = at;
        }
        else
        {
            gesture = Gesture::sun;
        }
        return;
    }
    if (!left)
    {
        if (gesture == Gesture::draw)
            footprint(strokeStart);
        if (gesture == Gesture::ball)
        {
            // Keep the recent throw direction, including vertical motion.
            sim.velocity = throwSpeed;
            if (length(throwSpeed) > 1.05f)
                sim.velocity.y += 1.3f;
        }
        cancelGesture();
        return;
    }
    if (gesture == Gesture::sun)
    {
        sim.moveSun(sim.target.yaw + dx * scale * 1.75f, sim.target.elevation - dy * scale * 1.23f);
    }
    else if (gesture == Gesture::ball)
    {
        Vec next = ray.origin + ray.direction * grabDepth + grabOffset;
        if (hit && ray.direction.y < -.31f)
        {
            Vec lower = at + Vec(0, .19f, 0) + flat(grabOffset);
            next = mix(next, lower, smooth(-.31f, -.58f, ray.direction.y));
        }
        next.x = std::clamp(next.x, -Simulation::limit, Simulation::limit);
        next.z = std::clamp(next.z, -Simulation::limit, Simulation::limit);
        next.y = std::clamp(next.y, sim.ground.height(next) + .087f, 4.7f);
        Vec v = (next - sim.goal) / std::max(.0001f, dt);
        if (length(v) > 14)
            v = unit(v) * 14;
        throwSpeed = mix(throwSpeed, v, 1 - expf(-dt * 17.f));
        sim.goal = next;
    }
    else if (gesture == Gesture::draw || gesture == Gesture::stroke)
    {
        if (sq(p.x - click.x) + sq(p.y - click.y) > 16)
            gesture = Gesture::stroke;
        if (hit && gesture == Gesture::stroke && length(at - strokeStart) > .007f)
        {
            sim.brush(strokeStart, at);
            strokeStart = at;
            previousClick = -100;
        }
    }
}

void SnowPath::throwAtTree()
{
    if (walker.active)
        walk(false);
    cancelGesture();
    loop = followLaunch = false;
    shot = 0;
    // The trunk collision drives the branches and the secondary shower.
    auto& tree = sim.ground.trees[4];
    Vec direction = unit(Vec(tree.x, 0, tree.z));
    Vec launch = direction * 2.7f;
    view.aim({-2.09f, 1.865f, -.97f}, {tree.x * .80f, 3.74f, tree.z * .80f}, 60);
    sim.put(sim.ground.point(launch.x, launch.z) + Vec(0, .82f, 0), direction * 9.35f + Vec(0, 2.38f, 0));
}

namespace
{
const Vec dropTarget{-1.14f, 0, -.54f};
}

void SnowPath::dropView(float progress)
{
    Vec p = sim.ground.point(dropTarget.x, dropTarget.z);
    view.aim(p + Vec(1.91f - .36f * progress, .51f, -3.3f + .35f * progress), p + Vec(0, .61f, 0), 49);
}

void SnowPath::drop()
{
    if (walker.active)
        walk(false);
    cancelGesture();
    loop = followLaunch = false;
    shot = 0;
    dropView(0);
    sim.put(sim.ground.point(dropTarget.x, dropTarget.z) + Vec(0, 4.f + Simulation::radius, 0));
}

// A quiet lighting study. The same side light crosses the path, the channel
// the ball cuts and untouched snow. Leave time for the weather to bury them.
void SnowPath::trail()
{
    if (walker.active)
        walk(false);
    cancelGesture();
    loop = followLaunch = false;
    previousClick = -100;
    sim.clear(true);
    selectShot(5);
    Vec ahead = dir(-.859f), right = dir(-.859f + pi * .5f);
    Vec previous{};
    for (int i = 0; i < 10; ++i)
    {
        float u = i * .536f - 2.87f;
        float x = -.48f + .221f * sinf(1.63f * u);
        Vec p = ahead * u + right * x;
        if (sim.deep() > .03f)
        {
            Vec centre = sim.sole(p) + Vec(0, .073f, 0);
            if (i)
                sim.plow(previous, centre, Simulation::strideRadius);
            previous = centre;
        }
        sim.foot(p + right * (i % 2 == 0 ? -.103f : .103f),
                 -.859f + .296f * cosf(1.62f * u) + (i % 2 == 0 ? -.152f : .152f), i % 2 == 0, .91f);
    }
    Vec start = ahead * -3.55f - right * 2.73f;
    sim.put(sim.ground.point(start.x, start.z) + Vec(0, .32f, 0), ahead * 3.26f + right * .81f);
    XMStoreFloat4(&sim.spin, XMQuaternionRotationRollPitchYaw(1.27f, .39f, -.435f));
}

void SnowPath::cycleSnow()
{
    sim.snowType = SnowType((sim.snowType + 1) % SNOW_TYPES);
    // Keep footprints next to one another when testing the three materials.
    // In the fixed comparison shot, repeat the same launch on clean snow.
    if (route == Route::orbit || route == Route::stroll || route == Route::shade || route == Route::boughs)
        walk(true, route);
    else if (!walker.active && shot == 5)
        trail();
    else if (walker.active)
    {
        for (int i = 0; i < 2; ++i)
        {
            Vec offset = dir(walker.yaw) * .036f;
            Vec p = walker.feet[i] + offset;
            if (walker.grounded)
                walker.planted[i] = walker.feet[i] = sim.foot(p, walker.yaw, !i) - offset;
        }
    }
    message(std::string(sim.profile().name) + "     /     M    Change snow type");
}

void SnowPath::inputs(float dt)
{
    auto key = [](int ch) { return Press(BUTTON(ch)); };
    if (Press(KEYBOARD_BUTTON_ESCAPE))
    {
        if (help)
            help = false;
        else if (tour)
            tourMode(false);
        else
            wi::platform::Exit();
        return;
    }
    if (Press(KEYBOARD_BUTTON_F1))
    {
        // The tour owns the effect toggles. Release them when opening the panel.
        if (tour)
            tourMode(false);
        help = !help;
        hud = true;
        cancelGesture();
    }
    if (Press(KEYBOARD_BUTTON_F2))
    {
        hud = !hud;
        help = false;
    }
    if (Press(KEYBOARD_BUTTON_F3))
    {
        stats = !stats;
        hud = true;
    }
    if (key('T'))
    {
        help = false;
        tourMode(!tour);
        return;
    }
    if (tour)
    {
        if (key('P') || Press(KEYBOARD_BUTTON_SPACE))
            paused = !paused;
        return;
    }
    if (help)
    {
        const Panel layout(*this);
        const auto cursor = GetPointer();
        const int row = layout.hit(cursor);
        if (row >= 0 && (cursor.x != lastPointer.x || cursor.y != lastPointer.y))
            selected = row;
        lastPointer = {cursor.x, cursor.y};
        if (Press(MOUSE_BUTTON_LEFT))
        {
            if (row >= 0)
            {
                selected = row;
                setLayer(row, !sim.enabled[row]);
            }
            else
            {
                float x = cursor.x / layout.scale - layout.x, y = cursor.y / layout.scale - layout.y;
                if (x < 0 || x > 768 || y < 0 || y > 452 || (y < 69 && x > 638))
                    help = false;
            }
        }
        int step = int(Press(KEYBOARD_BUTTON_DOWN)) - int(Press(KEYBOARD_BUTTON_UP));
        selected = (selected + step + LAYER_COUNT) % LAYER_COUNT;
        if (Press(KEYBOARD_BUTTON_ENTER))
            setLayer(selected, !sim.enabled[selected]);
        if (Press(KEYBOARD_BUTTON_LEFT))
            setLayer(selected, false);
        if (Press(KEYBOARD_BUTTON_RIGHT))
            setLayer(selected, true);
    }
    else
    {
        if (Down(KEYBOARD_BUTTON_RIGHT) || Down(KEYBOARD_BUTTON_LEFT) || Down(KEYBOARD_BUTTON_DOWN)
            || Down(KEYBOARD_BUTTON_UP))
        {
            loop = followLaunch = false;
            route = Route::manual;
        }
        view.yaw += dt * 1.65f * float(Down(KEYBOARD_BUTTON_RIGHT) - Down(KEYBOARD_BUTTON_LEFT));
        float tilt = dt * 1.12f * float(Down(KEYBOARD_BUTTON_DOWN) - Down(KEYBOARD_BUTTON_UP));
        view.pitch = std::clamp(view.pitch + tilt, walker.active ? -.12f : -.36f, 1.51f);
        pointer(dt);
    }
    if (Press(KEYBOARD_BUTTON_TAB) || (!walker.active && !help && (key('W') || key('A') || key('S') || key('D'))))
    {
        if (walker.active)
        {
            walk(false);
            selectShot(0);
            message("Clearing    /    Drag the ball");
        }
        else
        {
            walk(true);
            message("W A S D    Walk      Shift    Run      Space    Jump");
        }
    }
    if (Press(KEYBOARD_BUTTON_F4))
    {
        sim.nativeOnly = !sim.nativeOnly;
        if (!walker.active && shot == 0)
            selectShot(0);
        restart(loop);
        message(sim.nativeOnly ? "Deformation    /    Wicked Engine" : "Deformation    /    Granular snow");
    }
    if (key('R'))
    {
        restart();
        message("Snow reset");
    }
    if (key('F'))
    {
        sim.fresh = 1;
        native.reset = true;
        loop = followLaunch = false;
        message("Refilling tracks and branches");
    }
    if (key('L'))
    {
        if (walker.active)
            walk(false);
        if (!loop)
        {
            selectShot(0);
            restart(true);
        }
        else
            loop = followLaunch = false;
        message(loop ? "Auto launch    ON" : "Auto launch    OFF");
    }
    if (key('C'))
    {
        if (walker.active)
        {
            walk(false);
            selectShot(0);
        }
        else
            selectShot((shot + 1) % 6);
        static const char* names[] = {"Backlight", "Clearing", "Overhead", "Ice crystals", "Ice halo", "Trail"};
        message(names[shot]);
    }
    if (key('M'))
        cycleSnow();
    if (!help && key('O'))
    {
        bool shade = Down(KEYBOARD_BUTTON_LSHIFT) || Down(KEYBOARD_BUTTON_RSHIFT);
        walk(true, shade ? Route::shade : Route::orbit);
        message(std::string(sim.profile().name) + "     /     M    Snow type      H    Boots      WASD    Take over");
    }
    if (key('H') && walker.active)
    {
        walkCamera(!feetView);
        message(feetView ? "Boot close-up" : "Hiker view");
    }
    if (key('N'))
    {
        trail();
        message("Trail    /    F    Fill tracks");
    }
    if (!walker.active && Press(KEYBOARD_BUTTON_SPACE))
    {
        cancelGesture();
        loop = followLaunch = false;
        if (shot == 0)
        {
            selectShot(0);
            followLaunch = true;
        }
        sim.launch();
        nextDrop = elapsed + throwInterval;
    }
    if (key('B'))
    {
        if (Down(KEYBOARD_BUTTON_LSHIFT) || Down(KEYBOARD_BUTTON_RSHIFT))
        {
            walk(true, Route::boughs);
            message("Under the branches    /    K    Shake tree    /    WASD    Take over");
        }
        else
            throwAtTree();
    }
    if (key('K'))
    {
        auto closest = walker.active && walker.grounded ? walker.shake(sim) : TREE_COUNT;
        if (closest == TREE_COUNT)
            message("Move closer to a spruce    /    Shift + B    Guided walk");
        else if (!sim.canShake(closest))
            message(sim.enabled[COVER] ? "Branches are bare    /    F    Add snow" : "Enable Snow cover in F1");
    }
    if (key('G'))
        drop();
    if (key('V'))
    {
        slow = !slow;
        message(slow ? "Slow motion    0.25x" : "Normal speed");
    }
    for (int i = 0; i < LIGHT_COUNT; i++)
    {
        if (key('1' + i))
        {
            sim.setLight(i);
            message(presetNames[i]);
        }
    }
    if (Down(BUTTON('Q')) || Down(BUTTON('E')))
        adjustWind(float(Down(BUTTON('E')) - Down(BUTTON('Q'))) * dt * 4.6f);
    if (Down(BUTTON('Z')) || Down(BUTTON('X')))
    {
        sim.fall = sat(sim.fall + float(Down(BUTTON('X')) - Down(BUTTON('Z'))) * dt * .6f);
        message("Snowfall   " + std::to_string(int(sim.fall * 100 + .5f)) + "%");
    }
}
} // namespace snow
