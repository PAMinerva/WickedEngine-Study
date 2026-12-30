#include "Snow.h"

namespace snow
{
SnowPath::Panel::Panel(const SnowPath& path)
{
    const float w = path.GetLogicalWidth(), h = path.GetLogicalHeight();
    scale = std::min({w / 824.f, h / 494.f, std::max(1.f, h / 870.f)});
    width = w / scale;
    height = h / scale;
    x = (width - 768) / 2;
    y = (height - 452) / 2;
}

int SnowPath::Panel::hit(XMFLOAT4 pointer) const
{
    const float u = pointer.x / scale - x - effectX, v = pointer.y / scale - y - effectY;
    if (u < 0 || u >= effectWidth || v < 0 || v >= lineHeight * LAYER_COUNT)
        return -1;
    return int(v / lineHeight);
}

void SnowPath::overlay(CommandList cmd) const
{
    const Panel layout(*this);
    const float scale = layout.scale, width = layout.width, height = layout.height;
    const wi::Color white(249, 250, 253), orange(255, 176, 112), slate(182, 200, 221), quiet(132, 157, 186);
    auto panel = [&](float x, float y, float a, float b, XMFLOAT4 color, float rounding = 0) {
        wi::image::Params p(x * scale, y * scale, a * scale, b * scale, color);
        if (rounding > 0)
        {
            p.enableCornerRounding();
            for (auto& c : p.corners_rounding)
                c.radius = rounding * scale;
        }
        wi::image::Draw(wi::texturehelper::getWhite(), p, cmd);
    };
    auto label = [&](const std::string& str, float x, float y, int size, wi::Color color, float bold = .0f,
                     float spacing = 0.f, bool shadow = false) {
        wi::font::Params p(x * scale, y * scale, int(std::round(size * scale)), wi::font::WIFALIGN_LEFT,
                           wi::font::WIFALIGN_CENTER, color);
        p.spacingX = spacing * scale;
        p.bolden = bold;
        if (shadow)
        {
            p.shadowColor = wi::Color(9, 17, 29, 235);
            p.shadow_softness = .94f;
            p.shadow_bolden = .47f;
            p.shadow_offset_y = 1.6f;
        }
        wi::font::Draw(str, p, cmd);
    };
    if (help)
    {
        const float x = layout.x, y = layout.y;
        panel(x, y, 768, 452, {.043f, .078f, .133f, .953f}, 18);
        label("SNOW", x + 27, y + 37, 30, white, .28f, 2);
        label("WICKED ENGINE", x + 143, y + 39, 13, slate, .06f, 1.8f);
        label(sim.nativeOnly ? "F4    Wicked deformation" : "F4    Granular snow", x + 411, y + 38, 16, slate,
              .12f);
        label("F1     Close", x + 652, y + 38, 16, white, .13f);
        panel(x + 27, y + 69, 714, 1, {.42f, .57f, .72f, .31f});
        label("CONTROLS", x + 28, y + 95, 14, orange, .20f, 1.9f);
        label("EFFECTS", x + 436, y + 95, 14, orange, .20f, 1.9f);
        panel(x + 406, y + 90, 1, 325, {.42f, .57f, .72f, .22f});
        const char* keys[][2] = {{"Tab", "Switch between hiker and clearing"},
                                 {"W A S D", "Move    /    Hold Shift to run"},
                                 {"Space", "Jump or launch the ball"},
                                 {"Click", "Leave a footprint or a trail"},
                                 {"Left drag", "Dig, throw the ball or move the sun"},
                                 {"Right drag", "Orbit    /    Scroll to zoom"},
                                 {"C   /   B", "Change view or hit the spruce"},
                                 {"G   /   V", "Drop the ball or toggle slow motion"},
                                 {"1 2 3 4 5 6", "Lighting and weather"},
                                 {"Q E   /   Z X", "Wind speed and snowfall"},
                                 {"F   /   R", "Refill or reset the snow"},
                                 {"L   /   T", "Auto launch or tour"},
                                 {"M   /   N", "Snow type or trail view"},
                                 {"H   /   O", "Boot close-up or guided walk"},
                                 {"Shift + O", "Walk into the shade"},
                                 {"Shift + B", "Brush past low branches"},
                                 {"K", "Shake a nearby spruce"},
                                 {"F2   /   F3", "Toggle UI or performance stats"}};
        for (size_t i = 0; i < arraysize(keys); i++)
        {
            float line = y + 121 + i * 17.96f;
            label(keys[i][0], x + 28, line, 16, white, .21f);
            label(keys[i][1], x + 146, line, 16, slate);
        }
        for (int i = 0; i < LAYER_COUNT; i++)
        {
            float line = y + Panel::effectY + (i + .5f) * Panel::lineHeight;
            bool available = i != REFILL || (sim.enabled[DEFORM] && !sim.nativeOnly);
            bool active = sim.enabled[i] && available;
            if (selected == i)
                panel(x + Panel::effectX, line - 12, Panel::effectWidth, Panel::lineHeight, {.17f, .26f, .36f, .88f},
                      5);
            label(i < 9 ? "0" + std::to_string(i + 1) : std::to_string(i + 1), x + 436, line, 14,
                  i == selected ? orange : quiet, .12f);
            label(layerNames[i], x + 477, line, 17, active ? white : quiet, i == selected ? .19f : 0);
            label(!available ? "--" : active ? "ON" : "OFF", x + 695, line, 14, active ? orange : quiet, .22f);
        }
        const char* tip = "Click an effect or use arrow keys and Enter";
        if (selected == REFILL && !sim.enabled[DEFORM])
            tip = "Enable Deformation first";
        else if (selected == REFILL && sim.nativeOnly)
            tip = "Press F4 to switch back to granular snow";
        label(tip, x + 436, y + 419, 14, slate);
        return;
    }
    if (tour)
    {
        static const char* notes[] = {"Skylight gives the shadows a blue tint.",
                                      "Wind carves ridges and hollows.",
                                      "Snow settles on the ball and branches.",
                                      "Each step packs snow down and lifts the edges.",
                                      "Light passes through the thinnest edges.",
                                      "Look closely for plates and needles of ice.",
                                      "Each crystal catches the sun for an instant.",
                                      "Clumps leave trails of powder in the air.",
                                      "Wind carries falling flakes sideways.",
                                      "Fine snow skims over the ridges.",
                                      "Fresh snow fills the footprints.",
                                      "Airborne ice crystals bend sunlight."};
        float x = width * .052f, y = height * .115f;
        if (stage >= terrain && stage < finale)
        {
            bool layer = stage >= 0 && stage < LAYER_COUNT;
            // Keep the text legible over a sunlit ridge. This vignette only
            // affects the tour captions, after tone mapping and antialiasing.
            float halfWidth = layer ? 652.f : 483.f;
            float halfHeight = layer ? 246.f : 176.f;
            wi::image::Params shade((x + (layer ? 180.f : 120.f) - halfWidth) * scale, (y + 36 - halfHeight) * scale,
                                    2 * halfWidth * scale, 2 * halfHeight * scale,
                                    XMFLOAT4(.023f, .038f, .068f, layer ? .51f : .39f));
            wi::image::Draw(&snow.titleShade, shade, cmd);
            std::string title = layer                                             ? layerNames[stage]
                                : stage == terrain                                ? "Terrain"
                                : stage == hike || stage == firm || stage == wade ? sim.profile().name
                                : stage == spruce                                 ? "Under the branches"
                                : stage == lane                                   ? "On the trail"
                                                                                  : presetNames[sim.preset];
            if (layer)
            {
                char num[64];
                snprintf(num, sizeof(num), "SNOW    /    %02d    OF    12", stage + 1);
                label(num, x + 2, y, 16, white, .23f, .78f, true);
            }
            label(title, x, y + 43, 47, white, .31f, .06f, true);
            if (layer)
                label(notes[stage], x + 2, y + 88, 21, white, .16f, 0, true);
            else if (stage == lane)
                label("Snowfall in fast motion", x + 2, y + 88, 21, white, .16f, 0, true);
        }
        panel(0, height - 3, width * tourFraction, 3, {1, .75f, .49f, .95f});
        if (paused)
            label("Paused     /     Press Space to resume", x, height - 42, 18, white, .18f, 0, true);
    }
    else if (caption > 0 || hint > 0)
    {
        std::string text = "Tab    Walk      O    Guided walk      M    Snow type      N    Trail      T    Tour      F1    Controls";
        if (walker.active)
            text = "W A S D    Walk      M    Snow type      H    Boots      F1    Controls";
        if (route == Route::boughs)
            text = "K    Shake tree      Shift + B    Replay      B    Throw ball      F1    Controls";
        if (caption > 0)
            text = notice;
        const float a = smooth(0, .35f, caption > 0 ? caption : hint);
        wi::font::Params p(0, 0, int(std::round(17 * scale)));
        p.bolden = .1f;
        float len = wi::font::TextWidth(text, p) / scale;
        float x = (width - len) * .5f;
        panel(x - 19, height - 62, len + 38, 39, {.04f, .074f, .127f, .77f * a}, 19);
        label(text, x, height - 42, 17, wi::Color(250, 251, 253, uint8_t(255 * a)), .1f);
    }
    if (stats && frameMs > 0)
    {
        char line[128];
        snprintf(line, sizeof(line), "%s     %.0f fps     %.1f ms      %u x %u      %u particles", sim.profile().name,
                 1000.f / frameMs, frameMs, GetPhysicalWidth(), GetPhysicalHeight(), snow.particleCount);
        label(line, 19, 25, 16, white, .15f, 0, true);
    }
}
} // namespace snow
