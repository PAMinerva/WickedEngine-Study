# Snow assets

The demo loads the files in this directory directly. You can run it offline without regenerating any assets.

| File | Source and use |
| --- | --- |
| `Ball.glb` | Original sphere mesh. The material in [world.hlsl](../shaders/world.hlsl) keeps the seams, stripe and accumulated snow aligned with the ball as it rolls. |
| `Explorer.glb` | Original articulated hiker with PBR materials and embedded fabric textures. `Walker` uses the node names and origins to animate the joints. |
| `Shoots.png` | Procedural masks for eight spruce shoots on nearby trees. The channels encode lighting, new growth, wood and coverage. The shadow pass uses the same masks. |
| `snow_02_diff_2k.jpg`, `snow_02_nor_dx_2k.jpg`, `snow_02_disp_2k.jpg` | [Snow 02 by Rob Tuytel](https://polyhaven.com/a/snow_02), Poly Haven, CC0. Colour, DirectX normal and displacement maps at 2K. |
| `WinterSky.hdr` | [Kloppenheim 06 (Pure Sky) by Greg Zaal, sky by Jarod Guest](https://polyhaven.com/a/kloppenheim_06_puresky), Poly Haven, CC0. Renamed 2K HDR panorama. |
| `Spruce.glb`, `SpruceFar.glb`, `Spruce.png` | Adapted from [Snowy Norway Spruce v1 by tevy](https://tevy.dev/models/snowy-spruce), CC0. Two levels of detail and a needle mask for the distant forest. |

## Regenerating the assets

To rebuild the ball, hiker and shoot masks, run these optional commands from `Samples/Snow`. They use only the Python 3 standard library and overwrite the three corresponding files.

```sh
python3 tools/make_assets.py
python3 tools/make_shoots.py
```

The outer forest uses [LOD0](https://tevy.dev/models/snowy-spruce/v1/lod0.glb) at medium range and [LOD1](https://tevy.dev/models/snowy-spruce/v1/lod1.glb) for the most distant trees and the needle mask. The conversion used glTF Transform 4.5.1 to bake transforms into the vertices and decompress the meshes. The Basis texture was decoded to PNG. The shader computes the materials, so the models retain only positions, normals, indices and needle UVs. The far model uses a simplified version of LOD1 generated with meshoptimizer 0.25 at a ratio of 0.26 and a tolerance of 0.028.

## Licences and provenance

The seven files from [Poly Haven](https://polyhaven.com/license) and [tevy](https://tevy.dev/models/snowy-spruce) are available under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). You can modify them and redistribute them with the demo. The C++ code generates the nearby spruces, snowfield and mountains at startup.

You can compare the MD5 checksums of the four Poly Haven files with the published metadata for [Snow 02](https://api.polyhaven.com/files/snow_02) and [Kloppenheim 06](https://api.polyhaven.com/files/kloppenheim_06_puresky). Both converted spruce models retain tevy's CC0 notice in `asset.copyright`.

| Local file | MD5 published by Poly Haven |
| --- | --- |
| `snow_02_diff_2k.jpg` | `5541e5601951b071691238ddc70632c0` |
| `snow_02_nor_dx_2k.jpg` | `71ee69f028c6522f7f3e8f8d1e7a4c4d` |
| `snow_02_disp_2k.jpg` | `c7c8e7848b76819012cbac660a90a61c` |
| `WinterSky.hdr` | `590a829b3cf71216451655e601d542c6` |

The interface uses the Liberation Sans font embedded in Wicked Engine. See [third_party_software.txt](../../../third_party_software.txt) for the SIL Open Font License 1.1 and credits. The sample includes the [wobble-fx MIT licence](../LICENSE-wobble-fx.txt) for code adapted from dxu's work. Keep these notices with the [engine licence](../../../LICENSE.txt) when packaging the demo.
