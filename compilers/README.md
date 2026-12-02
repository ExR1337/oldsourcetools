# Old Source compilers

Valve's **vbsp**, **vvis** and **vrad** from the Source SDK 2013 (the 2025 Team Fortress 2 SDK code, Valve's version of 9 October 2026), changed so they write compiled maps in the **Old Source format**: maps they compile load in Old Source games without converting.

- `changes/src/...` – the 12 changed files, in the same folders as in Valve's code
- `oldsource_compilers.patch` – the same changes as one patch
- `../.github/workflows/build-compilers.yml` – GitHub builds the compilers on Windows whenever the changes change (or by hand: Actions > Build Old Source compilers > Run workflow); the result is the **OldSourceCompilers** artifact of the run and the **compilers-build** branch (the five files, INSTALL.txt and the build logs)
- `INSTALL.txt` – where the five built files go

## What is different from Valve's compilers

- **vrad**: light for models (leaf ambient lighting) is written as one light cube per leaf, like the Old Source compilers; static props always get vertex lighting, never per-texel lightmaps; it reads static props of version 4, 5, 6 and 10; maps without HDR lighting lose the HDR default cubemaps.
- **vbsp**: static props are written as version 5; default cubemaps as VTF 7.2.
- **vvis** runs in Windows **Efficiency mode** (EcoQoS) by default: Windows runs it at efficient clocks instead of boosting the processor as high as it can (the same as "Efficiency mode" in the Task Manager), because vvis keeps every thread fully busy for a long time and that pushed boost clocks and voltage very high on some processors. `-fullspeed` turns it off. **vrad** does the same with `-efficiency` (off unless given). Windows 10 1709 and newer; older Windows ignore it.
- **vvis** and **vrad** take `-maxclock <MHz>` (at most that clock) and `-noboost` (boost off): while the compiler runs it changes "Maximum processor frequency" or "Processor performance boost mode" in the active Windows power plan, and puts it back when it finishes, stops with an error or its window is closed. The old values are kept in a file in the temp folder first, so if the PC turns off in the middle, the next vbsp, vvis or vrad puts them back (cmdlib.cpp). Add the option to vvis's parameters in Hammer's Run Map (Expert), or to the vvis line of a compile preset in Old Source Port Tool.
- **All three**: no face ids, displacement collision lump or overlay fades (newer engine only); no `hammerid` / `mapversion` entity keys; the newer "no shadows" face bit and overlay render order are cleared.
- The banner: `Valve Software - vbsp.exe (Dec 2 2026, Old Source format)`.

Everything else is Valve's code unchanged. Valve's code: Copyright (c) Valve Corporation, under the SOURCE 1 SDK LICENSE (`LICENSE`, `thirdpartylegalnotices.txt`).

Changes for the Old Source format: ExR - made by Claude
