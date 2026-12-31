# Snow 4.9.1 · Wicked Engine

Explore a snowy alpine clearing in real time. Walk through three types of snow, throw a ball, brush past a spruce or watch the weather fill the tracks. Press **F4** to compare Wicked Engine's native mesh deformation with the sample's granular simulation under the same lighting.

Snow uses C++ and HLSL. At startup, Wicked Engine builds the scene from glTF models, local textures and procedural geometry. The sample needs no `.wiscene` file. The tour runs live in the same scene.

## Download for Windows x64

1. Sign in to GitHub and open the [builds on `ai-slop`](https://github.com/PAMinerva/WickedEngine-Study/actions?query=branch%3Aai-slop+event%3Apush).
2. Select the latest successful **Samples for Windows** run. Under **Artifacts**, click **Samples-Windows-x64** to download the ZIP.
3. Extract the entire ZIP into a writable folder and run `Snow/Snow.exe`. Keep `dxcompiler.dll` and `runtime` beside it. The first launch compiles shaders and can take a while.

Press **T** for the tour, **O** for a guided walk or **F1** for controls.

## Build from source

Snow has a standalone CMake project under `Samples/Snow`. To get the sample and the matching version of Wicked Engine together, run

```sh
git clone --depth 1 --branch ai-slop https://github.com/PAMinerva/WickedEngine-Study.git
cd WickedEngine-Study
```

Run the commands below from the repository root. On first launch, Wicked compiles shaders and creates the graphics pipelines. The demo keeps the window responsive and waits for those jobs to finish before starting a walk or recording the first frame. The repository includes DXC and all [assets](assets/README.md), so the demo runs offline.

### Windows x64

Use Visual Studio 2022 with **Desktop development with C++**, the Windows SDK and [CMake 3.21 or later](https://cmake.org/cmake/help/latest/generator/Visual%20Studio%2017%202022.html). Open PowerShell in the repository root. These commands generate a separate project for Snow and build it with Wicked Engine.

```powershell
cmake -S Samples/Snow -B build/snow-win -G "Visual Studio 17 2022" -A x64
cmake --build build/snow-win --config Release --target Snow
.\build\snow-win\Release\Snow.exe --tour
```

Wicked Engine defaults to **DirectX 12** on Windows. To try Vulkan, run `.\build\snow-win\Release\Snow.exe vulkan --tour`. Run with `--help` to see the sample options.

For a quick rendering check, run

```powershell
.\build\snow-win\Release\Snow.exe --hidden --width 960 --height 540 --frames 90 --capture Snow.png
```

Look for `Snow.png` in the directory where you ran the command and `Snow.log` beside the executable. Keep `Snow.exe`, `dxcompiler.dll` and the entire `runtime` folder together in a writable directory. CMake copies the assets and shader sources there for the default build.

**Verification.** On each push to `ai-slop`, the [Windows workflow](../../.github/workflows/samples-windows.yml) builds [all the samples added on this branch](../README.md) with Visual Studio 2022. It runs `Snow.exe --help` from the package before uploading it. This checks that the executable starts. Rendering still needs a Windows GPU test. The Linux cross-build also passed, and DXC compiled all 51 sample shader entry points to DXIL with Wicked Engine's root signature.

### Linux

```sh
./Samples/Snow/run.sh
```

The first run configures CMake and builds `Snow`. You'll need a C++17 compiler, CMake 3.19 or later, Ninja, SDL2 development libraries, a graphical session and a Vulkan GPU and driver compatible with Wicked Engine. Use `./Samples/Snow/run.sh --help` to list the command-line options.

To launch an existing build, run `./build/snow/Snow`. Keep the source tree in place because CMake records the asset paths at build time. Set `SNOW_BUILD_DIR` to choose a dedicated build directory or `CMAKE_BUILD_PARALLEL_LEVEL` to adjust the number of build jobs. If you have an older build in `build/Samples/Snow`, run `./Samples/Snow/run.sh` to create the separate build.

## Try the snow

**Compare the same walk.** Press **O**. The hiker walks a short distance, then the camera orbits the tracks. Press **H** for a close-up of the boots. Press **M** to repeat the walk on the next snow type. Each run uses the same direction and duration, so the hiker covers less ground in deep snow.

| Snow type | What to look for |
| --- | --- |
| Fresh snow (default) | Distinct prints, snow giving way around the heel and a puff of powder as the boot lifts. |
| Deep snow | The hiker sinks to the knees. A low bank rises on either side while the inner faces give way. A short puff of powder follows each advancing leg. |
| Packed snow | Shallow prints with a visible tread pattern, little spray and a ball that rolls farther. |

**Follow the trail into the shade.** Select **Deep snow** with **M** and press **Shift + O**. The trail curves under the spruces. Press **H** to see the edges from below and **V** to watch the powder move in slow motion. Use **W A S D** to take over. When you walk freely, **M** changes how the snow responds to new contacts and preserves existing tracks. **Tab** switches between the hiker and the clearing.

**Look at the rim in diffuse light.** Press **6** for an overcast sky, or start with `./Samples/Snow/run.sh --walk --deep --feet --light 5`. Walk into fresh snow, release **W** mid-stride and watch the snow just in front of the boots settle. Turn the camera to the side, then tap **A** or **D** to move a planted boot against the wall. Watch the edge just beyond the toe. A few grains can break away even when the body barely moves. Hold still and the small fall stops. Retrace the steps to see how little powder remains. The [deep snow notes](DEEP_SNOW.md) cover published techniques and observations from Ghost of Yōtei and explain the design choices in this sample.

**Watch the tracks fill in.** Press **N** to compare ten footprints with the groove left by a rolling ball in low sunlight. Automatic launches stop. Give the snowfall a minute to soften the edges and fill the hollows. **M** repeats the test on untouched snow. **F** speeds up the refill.

**Knock snow off a tree.** Press **Shift + B**. The hiker brushes past a low branch and stops beside the trunk. Watch the branch spring back as powder and heavier clumps fall. Press **K** to grab a branch within reach and shake the spruce. Use **B** to hit the trunk with the ball. Snowfall gradually covers the branches again. **F** speeds this up and **R** resets the scene. The guided walk restarts on untouched snow.

## Controls

| Key or gesture | Action |
| --- | --- |
| O | Start or repeat the guided walk and orbit the tracks. |
| H | Switch between the hiker view and a boot close-up. |
| Shift + O | Follow the curve from sunlight into the shade of the spruces. |
| Shift + B | Brush past low branches. Use **M** to replay on a different snow type and **H** to move closer. |
| K | While on foot, shake a nearby branch or trunk. |
| M | Cycle through fresh, deep and packed snow. |
| N | Set up the backlit trail with footprints and a rolling ball. |
| Tab, W A S D | Enter walk mode and move relative to the camera. Press Tab again to return to the clearing. |
| Shift, Space on foot | Hold Shift to run. Press Space to jump. Run into the ball to kick it. |
| Space in the clearing | Relaunch the ball diagonally and keep existing tracks. |
| G, B | Drop the ball from four metres or throw it at the spruce on the right. |
| V, L | Toggle quarter-speed playback or automatic launches. |
| Click the snow | Leave a footprint. Subsequent clicks can form a trail. |
| Left drag | Dig into the snow, pick up and throw the ball, or drag the sky to move the sun. |
| Right drag or Shift + left drag | Orbit the camera. The arrow keys also work. Scroll to zoom. |
| C | Cycle through backlight, clearing, overhead, ice crystals, ice halo and trail views. |
| 1–6 | Select golden hour, noon, sunset, moonlight, blizzard or overcast. The corresponding `--light` indices are 0–5. |
| Q / E, Z / X | Decrease or increase wind speed with Q / E and snowfall with Z / X. |
| F, R | Gradually cover tracks and branches with fresh snow or reset the snow immediately. |
| T | Start or stop the 66.5-second tour of twelve effects, three snow types and five lighting presets. |
| P or Space during the tour | Pause or resume the tour. The snow keeps moving. |
| F1 | Open or close the controls and effects panel. Opening it ends the tour. Click an effect or use the arrow keys and Enter. |
| F2, F3 | Toggle the interface or performance statistics. |
| F4 | Switch between Wicked Engine's native deformation and granular snow, then restart the scene. |
| Esc | Close the panel, leave the tour or quit the demo. |

**One click can leave several prints.** If the next click lands more than 18 cm and less than 4.2 m away within five seconds of simulation time, the demo divides the distance into steps of roughly 55 cm. The final print lands where you clicked. Wait at least five seconds for an isolated print.

## How the snow works

### Native deformation and granular detail

[NativeSnow.cpp](NativeSnow.cpp) creates a deformable mesh with 385 × 385 vertices and GPU colliders for the ball, feet and pointer. It uses [Wicked Engine's mesh deformation system](https://github.com/turanszkij/WickedEngine/commit/f3904b73357f9a79aff7f034d7720dbe01e52e1e). The first pass in [field.hlsl](shaders/field.hlsl) reads Wicked's `deformBuffer` directly on the GPU.

The interactive snowfield measures **18 × 18 m**. Granular mode refines contacts on a 2048 × 2048 grid, about 8.8 mm per cell. It tracks height, compression, loose snow and settling. Press **F4** to use the native mesh as the sole source of displacement. The lighting and materials stay the same.

[Simulation.cpp](Simulation.cpp) integrates motion, friction and rotation. Snow depth and resistance to compression determine how far objects sink and how much snow they displace. Crossing a compressed track ejects less snow. [Snow.cpp](Snow.cpp) uses inverse kinematics to animate the legs and keeps the camera clear of snowdrifts.

### Shaping the track

The compute passes in [field.hlsl](shaders/field.hlsl) build the track in stages.

1. **Compression.** In deep snow, `pressCS` uses the swept volume of the legs to shape the floor of the trench. A second sweep follows each boot. As a boot pivots or finishes planting, its toe and heel can shear the wall even after the hips stop. A narrow ridge caught between two planted boots loses support. The cut flares towards the top. On the outside a broad, shallow slope joins the undisturbed surface. Along the rim, `liftPatches` tracks contact with small patches fixed in world space. A cohesive patch lifts with a broad, nearly flat top. Loose powder forms a softer mound. Both profiles have the same integrated weight. The difference in load between the start and end of the sweep drives the lift. A second pass over that spot finds less snow to lift.
2. **Local collapse.** When a boot or shin cuts into deep snow, `subside` holds part of the displaced thickness briefly above its final level. The snow ahead of the toe and along both inner walls then settles under a critically damped response. Each cell stores two half-precision values in one 32-bit word, using 16 MiB for the field or 4 MiB with `--compact`. The fall rate varies between small patches fixed to the terrain. Each cell settles independently using elapsed time. A planted boot leaves only a thin layer free to fall.
3. **Lateral movement.** `mobiliseCS` estimates the sideways push of a shin, boot or ball. As a shin advances along one side of the trench, some of the pressure opening the trench also pushes grains towards that side. `driftCS` transfers thickness and momentum between neighbouring cells. Dry friction stops each patch within a few centimetres. Airborne powder and clumps follow their own trajectories.
4. **Settling.** `settleCS` applies the net change and limits the amount of snow that can fill the space under a boot or the ball. The two transport maps use 16 MiB in total, or 4 MiB with `--compact`. This thin-layer model approximates compaction. Only a fraction of the displaced snow builds up along the edges.
5. **Visible surface.** After settling, `crumbleCS` reuses the contact texture to reconstruct the visible surface. It samples the trench within a 5.5 cm radius and rounds off narrow ridges. Fine grains collect between prints on the floor, with larger clumps on the banks. This detail stays fixed to the ground and fades as the trench fills. The terrain, settled clumps and their shadows use this profile. The simulation continues to read the physical surface so the extra grain cannot trigger new waves. Native mode skips this reconstruction.
6. **Wall relief.** At close range, [`ledge`](shaders/common.hlsli) moves vertices sideways by up to 2.9 cm into the cut. A shallower recess below the lip creates small overhangs. The ground, glints and ice plates follow the fold. A clump resting on the lip spreads over the shelf as it settles.

### Lighting and material

* `bounceCS` in [field.hlsl](shaders/field.hlsl) estimates how much skylight reaches a hollow and how much sunlight reflects off its walls. It samples the local horizon in twelve directions across disturbed areas, including those outside the camera view. The half-resolution map uses 8 MiB, or 2 MiB with `--compact`.
* The [snow material](shaders/snowMaterial.hlsli) uses triplanar projection to keep the grain at a consistent scale on steep walls. It adds crystals at several scales in 3D space. Near the camera, a ray starts at the visible wall or fragment and follows the profile of the opposite rim towards the sun. The penumbra widens as the distance between the sides increases. Packed snow preserves the tread pattern on the floor. Contact shadows from the boots and ball also attenuate diffuse light.
* `mouthSun` checks whether sunlight can reach the opening through branches and past drifts. The rim can transmit a small amount of light. Where a tree or a drift blocks the sun, the lip and the wall share a diffuse sky response. The occlusion increases gradually with depth. Deeper inside, `hollowLight` uses the skylight from `bounceCS` once and limits the return from sunlit walls relative to the sky. This keeps the colour of the snow consistent across the lip in shadow. Direct sunlight and the shadows of boots, branches and clumps remain separate.
* In deep tracks, `powderProfile` measures depth and slope over about 16 cm. Diffuse light follows the shape of the wall at this scale. Small folds cast less pronounced shading while individual crystals remain visible. The transition is gradual between 23 and 35 cm of local depth and fades as falling snow fills the track. The calculation uses stored displacement and compression, so switching snow types with **M** preserves the appearance of existing tracks. On the floor, some grazing light follows small changes in slope around the grains.

### Clumps, powder and branches

[Granules.cpp](Granules.cpp) emits fragments in irregular clusters. Large slabs on the rim of a deep trench can break apart, dividing their original volume among the pieces. [clods.hlsl](shaders/clods.hlsl) handles contact with the deformed snow, rotation, bounce and deposition.

In deep snow, `seatShoulder` finds the crest and aligns a slab with the wall. A slab can have up to two smaller ends. They share a pivot and an outward stroke of up to 1.4 cm. During the first quarter of the lift they move together. Compaction, local cohesion and support under each end determine which seams give way. A weak end can tip back into the cut by up to 2.8 cm, exposing the matching fracture faces. Both ends finish on the original 65–100 ms clock. Each piece carries the shared motion in its own record so the GPU can process the whole group in parallel, even across a wrap in the buffer.

Each new break allocates part of the original volume to one to four loose pieces. `shedChip` locates the inner face on the GPU. Gravity pulls grains down the cut. Inelastic collisions let them lodge against the wall or settle on the floor. During a small turn `scuffedFace` checks the remaining drop near the boot, so a stationary boot cannot keep shedding grains. An advancing shin presses loose grains into the trail.

`foldStep` sheds powder along the short arc and shrinks the solid core by the same volume fraction. Powder collects across intact seams and at the foot of the wall. A folding piece only restarts local settling where it deposits powder. The embedded cores share the grain of the wall, cast shadows and can be dislodged again. The model approximates breakage at contact. Fractures do not travel across untouched ground.

Snowfall deposits powder and wind favours sheltered hollows. While a boot or the ball occupies a hollow, new snow builds up around it. In dry, still weather, tracks persist after the brief initial settling period. In the **F1** panel, turn off **Track refill** to keep flakes visible without automatically filling the tracks.

[air.hlsl](shaders/air.hlsl) transports velocity and density in a moving volume of 168 × 76 × 168 cells. Impacts, footsteps, clump trails and wind lifting powder off the ground feed the cloud. In deep snow the leading shin pushes powder forward. A lower puff trails the opposite heel. Both follow the gait, and the supply depends on how quickly the hiker enters fresh snow. Heavier clumps falling from branches also raise a puff near the ground.

[Canopy.cpp](Canopy.cpp) controls the branches of the 19 nearby procedural spruces. It uses the same segments to draw twigs, detect contact and distribute fragments. A passing shoulder or ball dislodges snow from the branch it touches. Shaking the trunk, running into it or pulling a branch by hand sends vibrations through the canopy. Flatter branches retain part of their load. Wind moves the needles and carries powder away. Only snowfall replenishes the canopy. The distant glTF trees form the background.

### Rendering and limits

[Landscape.cpp](Landscape.cpp) builds the terrain, nearby spruces and mountains. [Renderer.cpp](Renderer.cpp) integrates the passes into Wicked Engine's 3D render path. The [shaders](shaders/) handle diffuse light in the snow, shadows, crystals and depth of field. Outlines are disabled. The scene uses none of the `CARTOON` variants in the engine's shared shader cache.

This is a real-time visual simulation. The physical bed holds one height per cell. Small overhangs change the silhouette and shading. Collisions and terrain shadow traces use the underlying height field. To avoid a GPU-to-CPU readback every frame, the physics code uses a coarser estimate of compressed snow. Deposition, settling and snowfall rates are approximate. The distant forest and outer ridges are scenery.

## Reproducing scenes and running tests

Run these examples from the Wicked Engine root. On Windows, replace `./Samples/Snow/run.sh` with `.\build\snow-win\Release\Snow.exe`. Use `--compact` to reduce the simulation grid to 1024 × 1024 and lower the particle count. Use `--packed` for the firmer snow type. A hidden window (`--hidden`) still requires a display and GPU.

```sh
./Samples/Snow/run.sh --help
./Samples/Snow/run.sh --help-panel
./Samples/Snow/run.sh --walk --deep --feet
./Samples/Snow/run.sh --stroll --deep --feet --light 5 --slow
./Samples/Snow/run.sh --orbit --packed --feet
./Samples/Snow/run.sh --shade --deep --feet
./Samples/Snow/run.sh --boughs --deep --light 5
./Samples/Snow/run.sh --shake --deep --light 5
./Samples/Snow/run.sh --tree
./Samples/Snow/run.sh --trail --snowfall 0 --wind 0
./Samples/Snow/run.sh --tour
./Samples/Snow/run.sh --walk --compact
./Samples/Snow/run.sh --drop --slow
./Samples/Snow/run.sh --native
./Samples/Snow/run.sh --hidden --width 1536 --height 864 --fps 60 --frames 66 --capture Snow.png
./Samples/Snow/run.sh --hidden --autowalk --frames 180 --first 30 --stride 30 --sequence step-
```

With `--boughs` the hiker stops after brushing past a branch. Use `--shake` to add an automatic shake at the end of the walk. Captures with `--frames` use a fixed time step, 60 Hz by default. Add `--ui` to include captions or controls. On Linux the default log file is `build/snow/Snow.log`. The `Snow shader set` entry identifies the shader snapshot that the executable uses.

### Interaction tests on Linux

```sh
cmake --build build/snow --target SnowCheck
```

`SnowCheck` runs the [SDL interaction tests](tests/Smoke.h) in granular, native and compact modes. It checks materials, input, movement, deformation, refill, deposits and powder.

* **Transport.** For one second the tests sample GPU motion on both sides of the trail every other frame. They check that the push follows the moving leg, distant areas stay still and transport conserves volume.
* **Track shape.** The tests read back the visible geometry along a section the hiker has crossed. They check for a continuous floor between the boots, a wider section at 15% of local depth than at 70%, a gradual outer slope, edges that come to rest and unchanged snow in the distance.
* **Collapse and spray.** The tests sample the remaining drop on the left, right and ahead during a step, as the hiker stops, after a one-frame turn and at rest. They track loose grains separately from bonded pieces. They check the bounds of the settling response, the distance it reaches and the reduction in spray on a second pass.
* **Fracture and lighting.** The tests check that complementary break faces start together and that the pieces share the original volume. GPU readbacks track the initial lift, the separation of unsupported ends and the last movement before the clumps settle. The tests also measure deposits within 5.5 cm of the rim and light in a deep print as snow fills it.
* **Spruces.** Checks cover local contact, branch motion and cover on the GPU, trunk impacts, the **K** interaction, snow landing on the ground, resets and new snowfall restoring branch cover.

## Recording video

The Linux recording script writes a silent 1920 × 1080 MP4 at 60 fps directly from the renderer. It requires FFmpeg with libx264 and ffprobe. Choose a new filename. The script checks the frame count before saving the finished video.

```sh
./Samples/Snow/tools/record.sh --help
./Samples/Snow/tools/record.sh Snow.mp4 tour
./Samples/Snow/tools/record.sh Deep.mp4 deep
./Samples/Snow/tools/record.sh Shade.mp4 shade
./Samples/Snow/tools/record.sh Fresh.mp4 fresh
./Samples/Snow/tools/record.sh Packed.mp4 packed
./Samples/Snow/tools/record.sh Snowfall.mp4 snowfall
./Samples/Snow/tools/record.sh Spruce.mp4 spruce
```

The `tour` recording includes the English captions. The `deep`, `fresh` and `packed` recordings use the same guided walk and boot camera. Use `shade` for the bend under the trees and `spruce` for the branch interaction. The `snowfall` recording compresses two minutes of simulation into 15 seconds using the initial weather, without triggering the **F** shortcut.

## Integration and credits

To use Snow in another Wicked Engine checkout, copy `Samples/Snow` into it. This version was tested with [commit `c7cb0dd6762f`](https://github.com/turanszkij/WickedEngine/commit/c7cb0dd6762f50cda8112c5c856a563734394e76). The [sample's CMake project](CMakeLists.txt) uses the repository's `WickedEngine` target. For a manual Linux build, run these commands from the root of the checkout. To build with SDL3, add `-DWICKED_USE_SDL3=ON` to the first command.

```sh
cmake -S Samples/Snow -B build/snow -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build/snow --target Snow --parallel 4
./build/snow/Snow --tour
```

### Build and driver compatibility

* **glTF importer.** The editor's importer loads the ball, hiker and spruces. In the revision above, `tinygltf::FsCallbacks` leaves its `user_data` pointer uninitialised. CMake generates a private copy of the importer in the build directory with `callbacks{}` at the two affected sites. The source in `Editor` stays unchanged.
* **Linux, Vulkan and NVIDIA 620.85.02.** On an RTX 5060 Ti, the NVIDIA compiler aborted while creating the pipeline for `raytraceCS_rtapi`. A standalone Vulkan test reproduced the abort with the same SPIR-V module. Pipeline creation succeeded on an RTX 3060 Ti with the same driver. Wicked prepares this path tracing pipeline at startup, even though Snow uses `RenderPath3D` exclusively. On that driver version, when ray tracing is available and shaders compile at runtime, [prepareShaderCache](Renderer.cpp) substitutes a [no-op kernel](shaders/rasterOnly.hlsl) for that one entry in the sample's private `shaders/spirv/snow-raster/` cache. This disables path tracing in that configuration of the sample. Snow's own passes, Wicked's mesh deformation and Vulkan resource management run as usual. Builds with embedded shaders skip this workaround.
* **Vulkan shutdown.** Snow retires its swap chain and dynamic pipelines while SDL still owns the window. On Linux with NVIDIA 620.85.02, a compiler worker can still be active after the GPU and Wicked's jobs finish. On that driver, Snow checks for a short period of low process CPU use after shutting down its own workers and audio. This is a best-effort workaround limited to 400 samples at 25 ms intervals. It only affects exit.
* **Shader snapshots.** Each build uses a copy of the shaders identified by a hash of their contents. An existing executable keeps its matching data layout while you work on the next version. Rebuild the `Snow` target after editing C++ or HLSL. The development option `-DSNOW_LIVE_SHADERS=ON` reads files directly from the source tree on both platforms.

### Credits

The clearing layout, the breakdown into twelve effects, the interactions and some of the calculations are adapted from [dxu's wobble-fx/snow](https://github.com/dxu/wobble-fx/tree/main/snow) under the [MIT licence](LICENSE-wobble-fx.txt). The sample runs natively in C++ and HLSL. See the [asset notes](assets/README.md) for sources, CC0 licences and model generation tools.
