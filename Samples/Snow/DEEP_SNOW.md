# Deep snow in Ghost of Yōtei

Reference notes for the Wicked Engine Snow sample · 31 December 2026

## What Sucker Punch has published

[Adrian Bentley, Programming Director, PlayStation Blog, 23 October 2025](https://blog.playstation.com/2025/10/23/ghost-of-yotei-tech-deep-dive/) describes **real-time tessellation of deformable terrain**. When the character walks, rolls or fights, the game draws particles and geometry into a displacement buffer. Tessellation supplies enough vertices to show the detail. The buffer determines how to move those vertices. The article is also available [in Italian](https://blog.it.playstation.com/2025/10/23/analisi-tecnica-dettagliata-di-ghost-of-yotei/).

The team extended the system so trees and bushes can shed snow and emit snow particles. Stable screen-space noise produces the sparkle. Bentley also says that GPU particles can sample material, deformation and water flow. The article leaves open which particles use these inputs for each effect.

[Art Director Joanna Wang's interview with AUTOMATON](https://automaton-media.com/en/interviews/ghost-of-yotei-pushes-the-limits-of-draw-distance-far-beyond-its-predecessor-thanks-to-the-ps5s-capabilities-we-talk-to-the-devs-about-whats-changed/) discusses interactions with snow and trees. [Phillip Jenné](https://phillipjenne.artstation.com/projects/YG0RaY) describes how snow accumulates and melts on clothing and fur. [Eric Wohllaib's GDC talk](https://gdcvault.com/play/1035740/Ambient-Diffuse-Lighting-in-Ghost) covers indirect lighting. The GDC 2027 programme lists [Jesse Nicodemus's session on visual effects](https://schedule.gdconf.com/session/the-visual-effects-of-ghost-of-yotei/921978). Its public description gives no details about the snow algorithm.

## Observations from gameplay footage

Times are approximate and refer to the edits on YouTube. For comparison clips, the observations apply only to the Yōtei footage.

| Clip | Details relevant to this demo |
| --- | --- |
| [Footsteps and rolls](https://www.youtube.com/shorts/R4NZkmW4GWg) · 0–4 s and 12.5–18 s | Sections of the rim lift beside the leg. On the bend and after the roll, small clusters of snow alternate with intact stretches. Contact leaves marks on the floor of the track. |
| [Walking towards the camera](https://www.youtube.com/shorts/UfqG3YxXKCc) · upper half, 0–12 s | The profile of the track changes along the curve behind the character. Powder briefly obscures the point of contact. |
| [Running](https://www.youtube.com/shorts/n8f9Qqwntfk) · 10.5–15.5 s and 22.5–26 s | Fine spray rises along the character's side. Denser pieces and the broken ridge remain visible as the powder clears. |
| [Turning on the ridge](https://www.youtube.com/shorts/S2wfuS5fwwU?t=3) · 3.5–5.3 s | On the right, a slab lifts almost straight up. As the camera reveals the rim, several pieces overlap at irregular intervals. |
| [Walking in deep powder](https://www.youtube.com/watch?v=JYdhrHmJkEE&t=10s) · 0–11.5 s | The outer surface slopes gently up towards the rim. As the legs advance, short sections of the inner walls appear to sink. Around 10.4–10.9 s the snow just ahead of the character seems to keep settling briefly after the stop. The camera turns at the same time, making the extent of the drop hard to judge. |
| [After the landing](https://www.youtube.com/watch?v=JYdhrHmJkEE&t=22s) · 22–23 s | During a small shift of weight after the slide, a section of the edge near the leg appears to fall into the track. The movement is local and brief. |
| [Low branches](https://www.youtube.com/shorts/BymzlmGTHvM) · upper half at 0.8–2.1 s, full frame at 3.8–4.7 s and 5.9–7.4 s | Contact releases a local cloud. Through the powder, you can see which branches have shed their snow. |

## Open questions

The sources reviewed here give no specifications for the buffer format or lifetime, tessellation method, failure model or fragment count. The vertical lift is a visual observation. Camera motion and editing make it hard to tell whether a piece is a mesh, a particle or a raised part of the terrain. The clips also leave the exact timing of the motion uncertain.

## How this sample works

[NativeSnow.cpp](NativeSnow.cpp) uses Wicked Engine's mesh deformation. Granular mode refines the surface with a persistent height map and a [multiresolution grid](shaders/ground.hlsl). [Boot and leg contacts](shaders/field.hlsl) compress the snow. [Three-dimensional clumps](shaders/clods.hlsl) sample the surface and return loose material to the ground as they crumble. Fragments falling from trees can also add snow to the map when they land.

On the outer shoulder, the pressure of the advancing leg raises a shallow mound beneath the broken crust. On the inside, a boot or shin can dislodge snow from the leading edge and the sides. When forward travel stops, the simulation keeps following the actual sweep of the toe and heel as the hiker settles. Only cells cut by the boot or shin can hold up loose snow momentarily. This snow then falls into the cut with no rebound. Loose grains can slip down the inner face or lodge on a shelf. The [powder plume](shaders/air.hlsl) follows the leading leg and trailing heel and weakens as the supply of fresh snow runs out. These are separate effects. The lip can settle even when airborne powder is turned off.

[Canopy.cpp](Canopy.cpp) tracks the twigs on nearby spruces. A light brush affects one branch at a time. When the hiker shakes a tree, branches shed their snow after a delay that depends on their height. Branch cover and bending affect both the visible tree and its shadow. Falling clumps trail powder and can deposit snow inside the deformable area. Further snowfall covers the needles again.

The way patches lift together, the cross-section of the track, the shape of the clumps and the branch response are design choices for this sample. The physical terrain stores a single height at each point. Close to the camera the visible mesh also folds over the upper wall. Larger deposits retain a three-dimensional core.
