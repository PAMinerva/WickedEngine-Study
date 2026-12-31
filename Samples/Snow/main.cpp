#include "Snow.h"
#include "tests/Smoke.h"
#include <bitset>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <optional>

using namespace snow;

// The normal initialization screen ends while object pipelines can still
// be compiling. Keep the window responsive without ticking the scene.
struct SnowApplication final : wi::Application
{
    void Compose(wi::graphics::CommandList cmd) override
    {
        wi::Application::Compose(cmd);
        if (GetActivePath())
            return;
        const int remaining = wi::renderer::IsPipelineCreationActive();
        wi::font::Params label(canvas.GetLogicalWidth() * .5f, canvas.GetLogicalHeight() * .5f, 18,
                               wi::font::WIFALIGN_CENTER, wi::font::WIFALIGN_CENTER);
        wi::font::Draw("Preparing graphics pipelines   " + std::to_string(remaining), label, cmd);
    }
};

static Options parse(int argc, char** argv)
{
    Options o;
    for (int i = 1; i < argc; ++i)
    {
        std::string a = argv[i];
        auto next = [&]() { return i + 1 < argc ? argv[++i] : ""; };
        if (a == "--width")
            o.width = std::clamp(atoi(next()), 320, 7680);
        else if (a == "--height")
            o.height = std::clamp(atoi(next()), 180, 4320);
        else if (a == "--frames")
            o.frames = std::max(1, atoi(next()));
        else if (a == "--capture")
            o.capture = next();
        else if (a == "--sequence")
            o.sequence = next();
        else if (a == "--raw")
            o.raw = next();
        else if (a == "--stride")
            o.stride = std::max(1, atoi(next()));
        else if (a == "--first")
            o.first = std::max(0, atoi(next()));
        else if (a == "--shot")
            o.shot = std::clamp(atoi(next()), 0, 5);
        else if (a == "--trail")
            o.shot = 5;
        else if (a == "--light")
            o.light = std::clamp(atoi(next()), 0, LIGHT_COUNT - 1);
        else if (a == "--snowfall")
            o.snowfall = sat(float(atof(next())));
        else if (a == "--wind")
            o.wind = std::clamp(float(atof(next())), 0.f, 12.f);
        else if (a == "--fps")
            o.step = 1.f / std::clamp(atoi(next()), 15, 240);
        else if (a == "--hidden")
            o.hidden = true;
        else if (a == "--smoke")
            o.smoke = true;
        else if (a == "--native")
            o.native = true;
        else if (a == "--ui")
            o.showUI = true;
        else if (a == "--help-panel")
            o.showHelp = o.showUI = true;
        else if (a == "--tree")
            o.tree = true;
        else if (a == "--drop")
            o.drop = true;
        else if (a == "--slow")
            o.slow = true;
        else if (a == "--deep")
            o.type = DEEP;
        else if (a == "--packed")
            o.type = PACKED;
        else if (a == "--feet")
            o.walk = o.feet = true;
        else if (a == "--orbit")
            o.route = Route::orbit;
        else if (a == "--shade")
            o.route = Route::shade;
        else if (a == "--boughs" || a == "--shake")
        {
            o.route = Route::boughs;
            o.shake = a == "--shake";
        }
        else if (a == "--stroll")
            o.route = Route::stroll;
        else if (a == "--walk")
            o.walk = true;
        else if (a == "--autowalk")
            o.route = Route::jump;
        else if (a == "--tour")
            o.tour = true;
        else if (a == "--compact")
            o.compact = true;
    }
    o.walk |= o.route != Route::manual;
    if (o.smoke)
    {
        o.frames = Smoke::lengthFrames;
        o.type = FRESH;
        o.hidden = o.showUI = true;
        o.step = 1.f / 60;
    }
    if ((!o.capture.empty() || !o.sequence.empty() || !o.raw.empty() || o.hidden) && !o.frames)
        o.frames = 90;
    if (o.frames && o.step == 0)
        o.step = 1.f / 60;
    return o;
}

#if defined(SDL2) || defined(SDL3)
// Wicked samples button state once per render. Preserve both edges when
// a click or tap starts and ends between two frames, especially on cold
// pipelines. Leave subsequent events in SDL's queue to preserve their order.
struct ButtonEdges
{
#ifdef SDL2
    static constexpr int keys = SDL_NUM_SCANCODES;
    static constexpr auto keyDown = SDL_KEYDOWN, keyUp = SDL_KEYUP;
    static constexpr auto buttonDown = SDL_MOUSEBUTTONDOWN, buttonUp = SDL_MOUSEBUTTONUP;
#else
    static constexpr int keys = SDL_SCANCODE_COUNT;
    static constexpr auto keyDown = SDL_EVENT_KEY_DOWN, keyUp = SDL_EVENT_KEY_UP;
    static constexpr auto buttonDown = SDL_EVENT_MOUSE_BUTTON_DOWN, buttonUp = SDL_EVENT_MOUSE_BUTTON_UP;
#endif
    std::bitset<keys + 256> touched;
    std::optional<SDL_Event> pending;

    void begin() { touched.reset(); }

    bool poll(SDL_Event& e)
    {
        if (pending)
        {
            e = *pending;
            pending.reset();
        }
        else if (!SDL_PollEvent(&e))
            return false;
        int index = 0;
        if (e.type == keyDown || e.type == keyUp)
        {
            if (e.key.repeat)
                return true;
#ifdef SDL2
            index = e.key.keysym.scancode;
#else
            index = e.key.scancode;
#endif
        }
        else if (e.type == buttonDown || e.type == buttonUp)
            index = keys + e.button.button;
        else
            return true;
        if (touched[index])
        {
            pending = e;
            return false;
        }
        touched.set(index);
        return true;
    }
};
#elif defined(_WIN32)
static wi::Application* windowApp = nullptr;

static LRESULT CALLBACK events(HWND window, UINT message, WPARAM wp, LPARAM lp)
{
    if (message == WM_CLOSE)
    {
        PostQuitMessage(0);
        return 0;
    }
    if (message == WM_SIZE && wp != SIZE_MINIMIZED && windowApp && windowApp->swapChain.IsValid())
        windowApp->SetWindow(window);
    if (message == WM_DPICHANGED)
    {
        const auto& rect = *reinterpret_cast<const RECT*>(lp);
        SetWindowPos(window, nullptr, rect.left, rect.top, rect.right - rect.left, rect.bottom - rect.top,
                     SWP_NOZORDER | SWP_NOACTIVATE);
        return 0;
    }
    if (message == WM_INPUT)
        wi::input::rawinput::ParseMessage((void*)lp);
    return DefWindowProcW(window, message, wp, lp);
}
#endif
int main(int argc, char** argv)
{
    for (int i = 1; i < argc; ++i)
    {
        if (strcmp(argv[i], "--help") == 0 || strcmp(argv[i], "-h") == 0)
        {
            puts(R"(Snow 4.9.1  /  Wicked Engine
Snow [options]

Walking and interaction
  --walk                 Walk with WASD, hold Shift to run and press Space to jump
  --autowalk             Follow a scripted walk and jump
  --stroll               Walk slowly and stop on the trail
  --orbit                Walk a short distance, then orbit the tracks
  --shade                Follow the trail from sunlight into the shade
  --feet                 Start with a close-up of the hiker's boots
  --deep / --packed      Start in deep or packed snow (default is fresh snow)
  --snowfall 0..1        Set snowfall intensity
  --wind 0..12           Set wind speed in metres per second
  --tree                 Throw the ball at a spruce
  --boughs               Brush past low branches to knock off snow
  --shake                Brush past the branches, then shake the tree
  --drop                 Drop the ball from four metres
  --slow                 Run the simulation at quarter speed

Scene and display
  --tour                 Take a tour of the 12 effects and interactions
  --shot 0..5            Backlight, clearing, overhead, ice crystals, ice halo, trail
  --trail                Compare footprints with a ball track in low sunlight
  --light 0..5           Golden hour, noon, sunset, moonlight, blizzard, overcast
  --compact              Lower the simulation resolution and reduce the flake count
  --native               Use only Wicked Engine's mesh displacement
  --width W --height H   Set the window size in pixels
  --ui                   Include the interface in captures
  --help-panel           Open the controls and effects panel at startup

Capture and testing
  --frames N --fps F     Render N frames at a fixed time step (default is 60 Hz)
  --hidden               Hide the window (a display is still required)
  --capture file.png     Save the final frame
  --sequence prefix      Write numbered PNG frames
  --raw file             Write headerless RGBA8 frames
  --first N --stride N   Set the first frame and interval for --sequence and --raw
  --smoke                Run the interaction tests (SDL builds only)
  -h, --help             Show this help and exit

Press O for a guided walk, M to change snow type and H for a boot close-up.
F1 opens the controls and effects panel. Esc closes the panel, tour or demo.)");
            return 0;
        }
    }
    wi::arguments::Parse(argc, argv);
    Options options = parse(argc, argv);
#if !defined(SDL2) && !defined(SDL3)
    if (options.smoke)
    {
        fputs("--smoke requires SDL. To test rendering, try --frames 90 --capture Snow.png\n", stderr);
        return 4;
    }
#endif
    auto closeFile = [](FILE* file) { fclose(file); };
    std::unique_ptr<FILE, decltype(closeFile)> raw(nullptr, closeFile);
    wi::vector<uint8_t> pixels;
    if (!options.raw.empty())
    {
#ifdef _MSC_VER
        FILE* file = nullptr;
        fopen_s(&file, options.raw.c_str(), "wb");
        raw.reset(file);
#else
        raw.reset(fopen(options.raw.c_str(), "wb"));
#endif
        if (!raw)
        {
            perror(options.raw.c_str());
            return 3;
        }
    }
    std::string dir = wi::helper::GetDirectoryFromPath(wi::helper::GetExecutablePath());
    // Wicked checks the working directory for a Lua startup script. Isolate
    // this sample from other applications (including the Editor) while
    // keeping user-specified output paths relative to the launching shell.
    if (!options.capture.empty())
        options.capture = std::filesystem::absolute(options.capture).string();
    if (!options.sequence.empty())
        options.sequence = std::filesystem::absolute(options.sequence).string();
    std::filesystem::current_path(std::filesystem::u8path(dir));
    wi::backlog::SetLogFile(dir + "Snow.log");
    wi::renderer::SetShaderSourcePath(SNOW_ENGINE_SOURCES "shaders/");
    if (!wi::renderer::GetShaderDumpCount())
        wi::renderer::SetShaderPath(dir + "shaders/");
#if defined(SDL2) || defined(SDL3)
    constexpr const char* title = "Snow 4.9.1  /  Wicked Engine";
#endif
#ifdef SDL2
    auto system = sdl2::make_sdlsystem(SDL_INIT_VIDEO | SDL_INIT_AUDIO | SDL_INIT_EVENTS | SDL_INIT_GAMECONTROLLER);
    auto window =
        sdl2::make_window(title, SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED, options.width, options.height,
                          (options.hidden ? SDL_WINDOW_HIDDEN : SDL_WINDOW_SHOWN) | SDL_WINDOW_VULKAN
                              | SDL_WINDOW_RESIZABLE | SDL_WINDOW_ALLOW_HIGHDPI);
#elif defined(SDL3)
    auto system = sdl3::make_sdlsystem(SDL_INIT_VIDEO | SDL_INIT_AUDIO | SDL_INIT_EVENTS | SDL_INIT_GAMEPAD);
    auto window =
        sdl3::make_window(title, SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED, options.width, options.height,
                          (options.hidden ? SDL_WINDOW_HIDDEN : 0) | SDL_WINDOW_VULKAN | SDL_WINDOW_RESIZABLE
                              | SDL_WINDOW_HIGH_PIXEL_DENSITY);
#else
    SetProcessDpiAwarenessContext(DPI_AWARENESS_CONTEXT_PER_MONITOR_AWARE_V2);
    WNDCLASSEXW wc = {sizeof(wc)};
    wc.lpfnWndProc = events;
    wc.hInstance = GetModuleHandleW(nullptr);
    wc.hCursor = LoadCursor(nullptr, IDC_ARROW);
    wc.lpszClassName = L"WickedSnow";
    RegisterClassExW(&wc);
    RECT client{0, 0, options.width, options.height};
    AdjustWindowRect(&client, WS_OVERLAPPEDWINDOW, FALSE);
    auto window = CreateWindowExW(0, wc.lpszClassName, L"Snow 4.9.1  /  Wicked Engine", WS_OVERLAPPEDWINDOW, CW_USEDEFAULT,
                                  CW_USEDEFAULT, client.right - client.left, client.bottom - client.top, nullptr,
                                  nullptr, wc.hInstance, nullptr);
#endif
    // Destroy the Vulkan device before the SDL window and the validation
    // layer's process-wide tables, including on early returns.
    SnowApplication app;
    app.allow_hdr = false;
    app.swapChain.desc.vsync = options.frames == 0;
#if defined(SDL2) || defined(SDL3)
    if (!window)
    {
        fprintf(stderr, "Window: %s\n", SDL_GetError());
        return 1;
    }
    app.SetWindow(window.get());
#else
    if (!window)
    {
        fprintf(stderr, "Could not create the Snow window (Win32 error %lu)\n", GetLastError());
        return 1;
    }
    windowApp = &app;
    if (!options.hidden)
        ShowWindow(window, SW_SHOWDEFAULT);
    app.SetWindow(window);
#endif
    if (!Renderer::prepareShaderCache())
        return 2;
    app.Initialize();
    std::unique_ptr<SnowPath> path;
    bool done = false;
    int code = 0;
    Smoke smoke;
    wi::Timer timer;
#if defined(SDL2) || defined(SDL3)
    ButtonEdges events;
#endif
    while (!done)
    {
#if defined(SDL2) || defined(SDL3)
        SDL_Event e;
        events.begin();
        while (events.poll(e))
        {
#ifdef SDL2
            if (e.type == SDL_QUIT || (e.type == SDL_WINDOWEVENT && e.window.event == SDL_WINDOWEVENT_CLOSE))
                done = true;
            if (e.type == SDL_WINDOWEVENT && e.window.event == SDL_WINDOWEVENT_SIZE_CHANGED && e.window.data1 > 0
                && e.window.data2 > 0)
                app.SetWindow(window.get());
            if (e.type == SDL_WINDOWEVENT && !options.frames)
            {
                if (e.window.event == SDL_WINDOWEVENT_FOCUS_LOST)
                    app.is_window_active = false;
                if (e.window.event == SDL_WINDOWEVENT_FOCUS_GAINED)
                    app.is_window_active = true;
            }
#else
            if (e.type == SDL_EVENT_QUIT || e.type == SDL_EVENT_WINDOW_CLOSE_REQUESTED)
                done = true;
            if (e.type == SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED && e.window.data1 > 0 && e.window.data2 > 0)
                app.SetWindow(window.get());
            if (!options.frames && e.type == SDL_EVENT_WINDOW_FOCUS_LOST)
                app.is_window_active = false;
            if (e.type == SDL_EVENT_WINDOW_FOCUS_GAINED)
                app.is_window_active = true;
#endif
            wi::input::sdlinput::ProcessEvent(e);
        }
#else
        MSG msg;
        while (PeekMessage(&msg, nullptr, 0, 0, PM_REMOVE))
        {
            if (msg.message == WM_QUIT)
                done = true;
            TranslateMessage(&msg);
            DispatchMessage(&msg);
        }
        // Keep fixed-length captures running even with a hidden window.
        app.is_window_active = options.frames > 0 || GetForegroundWindow() == window;
#endif
        if (done)
            break;
        if (!path)
        {
            // Object pipelines keep compiling after engine initialization.
            // Wicked publishes them before the first update in app.Run().
            // Keep pumping events without advancing the walk or a capture.
            if (!wi::initializer::IsInitializeFinished() || wi::renderer::IsPipelineCreationActive())
            {
                if (options.hidden)
                    wi::helper::Sleep(10);
                else
                    app.Run();
                continue;
            }
            path = std::make_unique<SnowPath>(options);
            path->init(app.canvas);
            path->Load();
            if (path->failed)
            {
                code = 2;
                break;
            }
            app.ActivatePath(path.get());
        }
        if (options.smoke)
            smoke.feed(*path);
        app.Run();
        if (options.smoke)
            smoke.verify(*path);
        if (path->frames == 10)
            timer.record();
        bool read = false;
        auto readFrame = [&]() {
            if (read)
                return true;
            const auto& target = path->snow.display;
            if (!wi::helper::saveTextureToMemory(target, pixels)
                || pixels.size() != size_t(target.desc.width) * target.desc.height * 4)
                return false;
            // Wicked's FXAA can return edge luminance in alpha. Match the
            // opaque presentation pass when exporting PNG or RGBA video.
            for (size_t a = 3; a < pixels.size(); a += 4)
                pixels[a] = 255;
            read = true;
            return true;
        };
        auto save = [&](const std::string& filename) {
            if (!readFrame() || !wi::helper::saveTextureToFile(pixels, path->snow.display.desc, filename))
            {
                fprintf(stderr, "Cannot save %s\n", filename.c_str());
                code = 3;
                done = true;
            }
        };
        const bool exportFrame = path->frames >= options.first && (path->frames - options.first) % options.stride == 0;
        if (exportFrame && !options.sequence.empty())
        {
            char num[64];
            snprintf(num, sizeof(num), "%05d.png", path->frames);
            save(options.sequence + num);
        }
        if (raw && exportFrame)
        {
            // Fixed-size frames can be piped straight into an encoder. Reject
            // size changes so a resize cannot corrupt the rest of the stream.
            auto& target = path->snow.display;
            if (int(target.desc.width) != options.width || int(target.desc.height) != options.height || !readFrame()
                || fwrite(pixels.data(), 1, pixels.size(), raw.get()) != pixels.size())
            {
                fprintf(stderr, "Cannot write RGBA frame %d at %dx%d\n", path->frames, options.width, options.height);
                code = 3;
                done = true;
            }
        }
        if (options.frames > 0 && path->frames >= options.frames)
        {
            wi::graphics::GetDevice()->WaitForGPU();
            if (options.smoke && smoke.failures)
                code = 4;
            if (options.frames > 10)
                printf("Snow: %d frames, %.2f fps after warm-up\n", options.frames,
                       (options.frames - 10) / timer.elapsed_seconds());
            if (!options.capture.empty())
                save(options.capture);
            done = true;
        }
    }
    // Close promptly even if startup work is still using the device.
#if defined(SDL2) || defined(SDL3)
    SDL_HideWindow(window.get());
#else
    windowApp = nullptr;
    ShowWindow(window, SW_HIDE);
#endif
    if (!path)
        wi::initializer::WaitForInitializationsToFinish();
    while (wi::renderer::IsPipelineCreationActive())
        wi::helper::Sleep(10);
    if (raw && fflush(raw.get()) != 0)
        code = 3;
    wi::graphics::GetDevice()->WaitForGPU();
    app.ActivatePath(nullptr);
    path.reset();
    wi::scene::GetScene().Clear();
#if defined(SDL2) || defined(SDL3)
    auto* device = wi::graphics::GetDevice();
    if (device->GetShaderFormat() == wi::graphics::ShaderFormat::SPIRV)
    {
        // Vulkan lists retain their last swap chain until reuse. Recycle the
        // lists that presented this window while SDL still owns its surface.
        // Bound the loop in case another subsystem also holds a reference.
        for (int i = 0; i < 64 && app.swapChain.internal_state.use_count() > 1; ++i)
            device->BeginCommandList();
        app.swapChain = {};
        // Retire dynamic pipelines and the surface before tearing down the
        // device. Deferred deletes need a full buffer cycle plus one submit.
        device->ClearPipelineStateCache();
        device->SubmitCommandLists();
        device->FlushDeallocations();
        device->WaitForGPU();
    }
#endif
    wi::jobsystem::ShutDown();
    wi::audio::Deinitialize();
    Renderer::finishCompilation();
    return code;
}
