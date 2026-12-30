#include "Snow.h"

namespace snow
{
void SnowPath::tourMode(bool value)
{
    cancelGesture();
    if (walker.active)
        walk(false);
    // The breakdown needs all three kinds of snow, even when started
    // while comparing the native mesh. Restore those choices on exit.
    if (value)
    {
        beforeTour = {sim.snowType, feetView, sim.nativeOnly};
        sim.snowType = FRESH;
        feetView = sim.nativeOnly = false;
    }
    else
    {
        sim.snowType = beforeTour.type;
        feetView = beforeTour.feet;
        sim.nativeOnly = beforeTour.native;
    }
    tour = value;
    stage = intro - 1;
    paused = false;
    slow = false;
    playbackRate = 1;
    tourTime = tourStepTime = 0;
    sweepTime = -1;
    caption = 0;
    hint = value ? 0 : 4;
    sim.enabled.fill(true);
    sim.layers.fill(1);
    sim.ground.drifts = 1;
    sim.setLight(0, true);
    selectShot(0);
    restart(!value);
}

void SnowPath::reveal(int index, Vec pos, float scale)
{
    sim.enabled[index] = true;
    sweepPosition = pos;
    sweepIndex = index;
    sweepScale = scale;
    sweepTime = 0;
}

void SnowPath::playTour(float dt)
{
    // One clock drives the cuts, a separate clock drives the live simulation.
    // Pausing the tour holds a view while snow keeps falling.
    static constexpr float marks[] = {0,      3.35f,  4.65f,  6.65f,  8.70f,  10.85f,    13.35f, 15.55f,
                                      17.80f, 19.95f, 22.50f, 24.65f, 26.95f, 29.30f,    31.95f, 36.20f,
                                      40.90f, 48.40f, 51.45f, 56.40f, 63.00f, tourLength};
    static_assert(arraysize(marks) == finale + 4);
    float prev = tourTime;
    if (!paused)
        tourTime += dt;
    demoMotion = {};
    demoJump = false;
    if (tourTime >= marks[finale + 3])
    {
        tourMode(false);
        return;
    }
    int next = intro;
    while (tourTime >= marks[next + 3])
        ++next;
    bool entering = stage != next;
    stage = next;
    float start = marks[stage + 2];
    float t = tourTime - start;
    tourStepTime = t;
    float u = t / (marks[stage + 3] - start);
    tourFraction = tourTime / marks[finale + 3];
    Vec mark = sim.ground.point(-.36f, -.79f);
    if (entering)
    {
        if (stage >= 0 && stage < LAYER_COUNT)
        {
            bool close = stage >= SCATTER && stage <= GLINTS;
            reveal(stage, close ? mark : sim.pos, close ? .163f : 1.f);
        }
        switch (stage)
        {
            case terrain:
                sim.clear();
                sim.enabled.fill(false);
                sim.layers.fill(0);
                sim.ground.drifts = 0;
                sim.put({0, .30f, 0});
                sim.wind = 0;
                break;
            case DEFORM:
                tourStep = 0;
                sim.put(sim.ground.point(1.02f, .23f) + Vec(0, .302f, 0));
                break;
            case POWDER:
                sim.launch();
                break;
            case FLAKES:
                sim.fall = .94f;
                break;
            case STREAM:
                sim.wind = 6.9f;
                break;
            case REFILL:
                sim.fresh = .72f;
                sim.wind = 3.1f;
                break;
            case HALO:
                sim.wind = .8f;
                sim.fall = .71f;
                break;
            case hike:
                sim.clear();
                walk(true);
                break;
            case firm:
            case wade:
                sim.snowType = stage == firm ? PACKED : DEEP;
                sim.clear();
                feetView = true;
                walk(true);
                sim.put(sim.ground.point(3.54f, -.67f) + Vec(0, .22f, 0));
                break;
            case spruce:
                sim.snowType = FRESH;
                sim.clear();
                throwAtTree();
                break;
            case lane:
                sim.setLight(0, true);
                trail();
                break;
            case sky:
                sim.clear();
                sim.put(sim.ground.point(.5f, -.41f) + Vec(0, .42f, 0));
                selectShot(0);
                break;
            case finale:
                sim.setLight(0, true);
                sim.fall = .52f;
                sim.clear();
                drop();
                break;
        }
    }
    if (stage == finale)
    {
        // Ramp into slow motion just before the sphere strikes the surface.
        playbackRate = mix(1.f, .26f, smooth(.58f, .94f, t));
        dropView(u);
    }
    else if (stage == intro)
    {
        // Follow the ball past its first impact and let the wake settle.
        float follow = smooth(.82f, 2.43f, sim.pos.x);
        view.aim({1.66f - .29f * u + 1.23f * follow, .64f + .046f * u + .52f * follow, -2.83f - .28f * follow},
                 {-.42f + .18f * u + 1.65f * follow, .84f - .08f * follow, .35f}, 49);
    }
    else if (stage <= COVER)
    {
        float a = (tourTime - marks[1]) / (marks[5] - marks[1]);
        view.aim({.72f - .62f * a, 1.43f - .22f * a, -4.95f + .97f * a}, {.56f - .13f * a, 1.19f - .17f * a, 0}, 46);
    }
    else if (stage == DEFORM)
    {
        view.aim({1.63f - .25f * u, 1.24f - .15f * u, -3.68f + .3f * u}, {-.06f, .46f, -.23f}, 46);
        while (tourStep < 7 && t > .19f + .27f * tourStep)
        {
            Vec p = mark + dir(1.98f) * (.485f * (tourStep - 4));
            if (tourStep % 2)
                p = p + dir(1.98f + pi * .5f) * .169f;
            sim.foot(p, 1.98f, tourStep % 2 == 0);
            ++tourStep;
        }
    }
    else if (stage == SCATTER)
    {
        Vec rim = mark + Vec(-.024f, .011f, -.079f);
        view.aim(rim + Vec(.46f - .078f * u, .174f, -.378f), rim, 31 - 3 * u);
    }
    else if (stage == GRAIN)
    {
        Vec rim = mark + Vec(-.038f, .009f, -.084f);
        view.aim(rim + Vec(.24f - .025f * u, .083f - .012f * u, -.218f), rim, 24);
    }
    else if (stage == GLINTS)
    {
        view.aim(mark + Vec(.47f + .25f * u, .226f + .084f * u, -.54f - .36f * u), mark, 33);
    }
    else if (stage == POWDER)
    {
        view.aim({1.76f - .19f * u, .72f, -3.15f + .2f * u}, {-.29f + .3f * u, .81f, .15f}, 48);
    }
    else if (stage == FLAKES)
    {
        view.aim({1.33f - .29f * u, .73f - .13f * u, -2.64f + .36f * u}, {-.72f, .81f - .13f * u, .26f}, 46);
    }
    else if (stage == STREAM)
    {
        view.aim({1.04f - .47f * u, .60f - .095f * u, -2.28f + .47f * u}, {-.72f, .68f - .36f * u, .26f - .48f * u},
                 46 - 6 * u);
    }
    else if (stage == REFILL)
    {
        view.aim({.57f - .29f * u, .505f + .45f * u, -1.81f + .25f * u}, {-.72f, .32f - .096f * u, -.22f}, 40 + 6 * u);
    }
    else if (stage == HALO)
    {
        view.valley(u);
    }
    else if (stage == hike)
    {
        if (!paused && t < 3.72f)
        {
            demoMotion = dir(-.65f + .81f * sinf(t * 1.52f)) * (t > 1.17f && t < 2.8f ? 2.99f : 1.55f);
            demoJump = t > 1.8f && prev - start <= 1.8f;
        }
        view.yaw = -.48f + .97f * sinf(u * 4.54f);
        view.pitch = .245f + .24f * u;
        view.distance = 3.44f + .93f * u;
    }
    else if (stage == firm || stage == wade)
    {
        // Follow the same strides, then look back along the exposed bank.
        if (!paused)
            demoMotion = strollMotion(t);
        const float turn = smooth(3.06f, 7.38f, t);
        view.yaw = stage == firm ? -1.32f + .63f * u : -.72f - 1.48f * turn;
        view.pitch = stage == firm ? .588f - .125f * u : .326f + .174f * turn;
        view.distance = stage == firm ? 1.89f : 2.67f - .53f * turn;
    }
    else if (stage == lane)
    {
        if (t >= 2.47f && prev - start < 2.47f)
        {
            sim.fall = 1;
            sim.fresh = .415f;
            native.reset = true;
        }
    }
    else if (stage == spruce)
    {
        view.fov = (62 - 4 * u) * pi / 180.f;
    }
    else if (stage == sky)
    {
        int preset = std::min(4, 1 + int(t / 1.65f));
        if (sim.preset != preset)
            sim.setLight(preset);
        view.aim({1.24f + .42f * u, .9f, -3.12f}, {-.4f, 1.05f, .24f}, 51);
    }
}
} // namespace snow
