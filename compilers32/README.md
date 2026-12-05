# Old Source compilers (32-bit)

Valve's **vbsp**, **vvis** and **vrad** from the Source SDK 2013 **Singleplayer** code (Valve's `singleplayer` branch, the code Source SDK Base 2013 Singleplayer runs), built for **32-bit Windows** and changed so they write compiled maps in the **Old Source format**: maps they compile load in Old Source games without converting. They run from the `bin` folder of Source SDK Base 2013 Singleplayer.

These are the 32-bit counterpart of `../compilers` (the 64-bit compilers from the 2025 SDK code): the same Old Source changes, built the way Valve's own 32-bit compilers are (`/arch:SSE`, the Source SDK 2013 code), because the 64-bit vvis pushed some processors to higher clocks than every 32-bit vvis, up to crashing the PC.

- `changes/src/...` – the changed files (the Old Source format, and vrad's ambient occlusion and light bouncing off static props), in the same folders as in Valve's code
- `buildfixes/src/...` – what the 2013 code needs to build with Visual Studio 2022:
  - `public/tier0/memoverride.cpp` – Valve's own newer version (from the 2025 SDK code), written for the newer C runtime
  - `vpc_scripts/source_exe_win_win32_base.vpc`, `source_dll_win32_base.vpc` – without `pointeroverride.asm` (it only stood in for EncodePointer/DecodePointer on Windows XP SP1, and its build step calls `ml.exe` from where Visual Studio 2013 kept it)
  - `Directory.Build.targets` – links `legacy_stdio_definitions.lib` (Valve's prebuilt libraries call printf and friends as functions), makes the programs large address aware (4 GB of memory), and switches off only the warnings Visual Studio 2015 and newer added (Valve's projects treat warnings as errors; every other warning still stops the build)
- `oldsource_compilers32.patch` – all of it as one patch against Valve's code
- `../.github/workflows/build-compilers32.yml` – GitHub builds the compilers on Windows whenever these files change (or by hand: Actions > Build Old Source compilers (32-bit) > Run workflow); the result is the **OldSourceCompilers32** artifact of the run and the **compilers32-build** branch (the five files, INSTALL.txt and the build logs)
- `INSTALL.txt` – where the five built files go

## What is different from Valve's compilers

- **vrad: ambient occlusion** (`-ao`, `-aoscale`, `-aoradius`, `-aosamples`): from every lightmap pixel and static prop vertex, rays go out over the half sphere above it (cosine weighted, the same directions everywhere, so no noise); a ray that hits another surface within the radius darkens the point, the closer the more, rays reaching the sky don't. The result scales only the **bounced** light (direct light keeps its own shadows, the sky's ambient light already has its sky visibility). On brush faces it is measured at the luxel's sample with the face's own normal; on displacements at the luxel with the displacement's normal; at prop vertices without the prop itself (its smoothed normals would let rays into its own faces). Code: `lightmap.cpp` (end), `radial.cpp` (FinalLightFace), `vradstaticprops.cpp`, `vrad.cpp` (options), `vrad.h`, `lightmap.h`.
- **vrad: light bouncing off static props** (`-propbounce`, `-propbouncescale`, `-propbouncesamples`): Valve's vrad bounces light only between patches, so static props block bounced light but never send any back. Before the first bounce, every leaf patch sends rays over the half sphere above it (cosine weighted, the same directions everywhere); a ray that hits a static prop brings back the direct light that reaches the prop there (`ComputeDirectLightingAtPoint`: lights, sun, sky ambient) times the prop's reflectivity. The fraction of rays is the prop's form factor, the same measure the patch transfers use (they are normalized by 1/π and already stop at props), so nothing is counted twice; bump patches get it per bump direction as `GatherLight` does. The result is added to the first bounce's received light, so later bounces carry it on. A prop's reflectivity is the vertex-weighted average of its materials' `$basetexture` VTF header reflectivity for its skin (patch materials followed), scaled and clamped as world faces' are. Code: `vrad.cpp` (ComputePropBounce, BounceLight, options), `vradstaticprops.cpp` (end), `lightmap.cpp`, `vrad.h`.
- **vrad: see-through parts** – with `-textureshadows`, the rays of `-ao` and `-propbounce` pass where a prop's texture alpha is under one half (the triangles that cast texture shadows), as the shadows do.
- **vrad**: light for models (leaf ambient lighting) is written as one light cube per leaf, like the Old Source compilers; it reads static props of version 4, 5, 6 and 10; maps without HDR lighting lose the HDR default cubemaps.
- **vbsp**: static props are written as version 5; default cubemaps as VTF 7.2.
- **All three**: no face ids, displacement collision lump or overlay fades (newer engine only); no `hammerid` / `mapversion` entity keys; the newer "no shadows" face bit and overlay render order are cleared.
- The banner: `Valve Software - vbsp.exe (Dec 5 2026, Old Source format)`.

Everything else is Valve's code unchanged. Valve's code: Copyright (c) Valve Corporation, under the SOURCE 1 SDK LICENSE (`LICENSE`, `thirdpartylegalnotices.txt`).

Changes for the Old Source format: ExR - made by Claude
