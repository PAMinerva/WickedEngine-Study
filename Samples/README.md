# Wicked Engine samples for Windows x64

Each push to `ai-slop` runs [one Windows build](https://github.com/PAMinerva/WickedEngine-Study/actions?query=branch%3Aai-slop+event%3Apush). The samples added on this branch link against the same build of Wicked Engine. The original examples and templates keep their upstream build process.

## Download and run

Sign in to GitHub and open the latest successful **Samples for Windows** run. Click **Samples-Windows-x64** under **Artifacts** and extract the entire ZIP into a writable folder. Each sample has its own folder. Keep the executable, DLLs and runtime files together.

For Snow, launch `Snow/Snow.exe` and press **T** for the tour or **F1** for controls. The first launch compiles shaders and can take a while. See [Snow's README](Snow/README.md) for the controls and individual build instructions.

## Build all samples

With Visual Studio 2022, the C++ desktop workload, a Windows SDK and CMake 3.21 or later, run these commands from the repository root in PowerShell.

```powershell
cmake -S Samples -B build/samples-win -G "Visual Studio 17 2022" -A x64 -T host=x64 -DCMAKE_MSVC_RUNTIME_LIBRARY=MultiThreaded
cmake --build build/samples-win --config Release --target AllSamples --parallel 2
cmake --install build/samples-win --config Release --component Samples --prefix "$PWD/package"
.\package\Snow\Snow.exe --tour
```

The workflow checks every executable and runs `Snow.exe --help` without creating a graphics device. A Windows GPU is still needed to test rendering.

## Add a sample

Create a folder such as `Samples/Meadow` with a `main.cpp` and a `CMakeLists.txt` like this.

```cmake
add_executable(Meadow main.cpp)
target_link_libraries(Meadow PRIVATE WickedEngine)
```

Give the executable target the same name as its folder. The shared project discovers new folders automatically. Missing build files or a missing executable fail the build so a sample cannot silently drop out of the ZIP.

Put assets and shader sources in `$<TARGET_FILE_DIR:Meadow>/runtime` at build time. The packaging step copies that directory when present, along with `dxcompiler.dll`, Markdown files and licence notices. Use CMake's `install(... DESTINATION Meadow COMPONENT Samples)` for extra files such as additional DLLs. A sample that also builds on its own can use `if (NOT TARGET WickedEngine)` to load the engine only when needed.
