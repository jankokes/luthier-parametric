# 🎸 Luthier Parametric

**Multi-neck & multi-course parametric string instrument generator for Blender (4.2+).**

**Luthier Parametric** is a precision 3D procedural generator designed for 3D artists, luthiers, CAD workflows, CNC routing, and 3D printing. Generate historically accurate early instruments, modern multi-scale guitars, or completely custom multi-neck string banks at true-to-life millimeter dimensions.





[https://github.com](https://github.com/user-attachments/assets/ef8e5edd-980b-48dc-8b7e-52a163980969)





## ✨ Core Features

* **5 Parametric Headstock & Pegbox Styles:** Generate **Flat / Step-Down** (Fender-style), **Angled Solid** (Gibson-style), **Slotted** (Classical/Lute), **3D Pegbox & Carved Scroll** (Violin/Cello family with customizable turns, eye dimensions, and `1:X` tapered peg holes), or **Angled Harp / Zither Pinblocks**, complete with customizable `[Left, Right]` tuner layouts, row angles, and string-aligned hole routing.
* **4 Neck Heel Construction Styles:** Choose between **None (Set-Neck / Flush)**, **Spanish Heel** (with selectable **Ellipse**, **Parabola**, or **Gothic Arch** cap shapes, hyperbolic curve control, and sharp central spine), **Bolt-On Heel**, and **Neck-Through Body** extensions.
* **Per-String Bridge Intonation Compensation:** Fine-tune individual string speaking lengths via interactive EQ-style compensation sliders (with automatic linear interpolation between bass and treble extremes) directly on the bridge saddle.
* **Consistent Action & Bridge Height Control:** Automatically calculates string height and neck relief so action remains uniform across the entire fretboard, with independent bass/treble action and extra bridge height adjustments.
* **Multi-Neck & Multi-Course Architecture:** Supports an unlimited number of strings, grouped into single or multi-string courses (with customizable course spacing), across any number of independent necks or string banks (e.g., harp sections, drone strings, or extended bass borduns).
* **6 Historical & Modern Temperaments + Microtonal EDO:** Built-in support for **12-TET**, **Pythagorean**, **Just Intonation (5-Limit)**, **Quarter-Comma Meantone**, **Werckmeister III**, and **Vallotti**, plus custom Equal Divisions of the Octave (**5 to 72 EDO**) and selectable tonic key.
* **Fanned Frets (Multi-Scale):** Independent fan angles at both the nut and the bridge for ergonomic multi-scale instruments and harp-style fanned string layouts.
* **Compound Fretboard Radius & Romberg Bevel:** Independently adjustable fretboard radius at the nut and bridge, plus optional Romberg beveling for bowed instruments.
* **2 Scalloping Styles with Variable Depth:** Choose between **Classic (Symmetric)** and **Staggered (Asymmetric)** fretboard scalloping with continuously tapering depth from the nut to the bridge.
* **Variable Neck Profile:** Parametric neck carving with adjustable depth and asymmetric profile shaping from nut to heel.
* **Detailed 3D Hardware & Manifold Geometry:** Generates separate, clean, watertight (manifold) meshes ready for Boolean operations and 3D printing—including the neck, fretboard (with UV seam markings at fret positions), 3D T-profile frets (configurable crown width, crown height, tang width, and tang depth), slotted nut and bridge bones, headstock/scroll parts, and individual 3D strings scaled to exact gauges.
* **Fretted & Fretless Modes:** Any instrument can be generated in either a fretted or fretless configuration with one click.
* **Left-Handed Mirroring:** Instant left-handed conversion with properly flipped mesh normals.
* **Real-World Millimeter Scaling (`1 BU = 1 mm`):** Generates instruments at true-to-life luthier dimensions ready for CAD export, CNC routing, or 3D printing.
* **Dual Workflow (Sidebar & Live F9 Operator):** Build complex multi-neck instruments via the 3D Viewport Sidebar (`N > Luthier`) or quickly add and tweak necks live via `Add > Mesh` (`Shift + A`).
* **Automatic UV Seams on Fretboards:** Automatically marks fret positions as UV seams on the fretboard mesh for effortless wood grain and inlay texturing.
* **Custom String Gauges & Tunings:** Accepts standard thousandths-of-an-inch string gauge arrays (including nested lists for courses) and custom per-string tunings.
* **Custom User Presets:** Save and manage your own multi-neck or single-neck instrument configurations directly inside Blender.

---

## 🎻 16 Built-In Instrument Presets

| Plucked & Fretted | Bowed | Historical & Multi-Neck |
| :--- | :--- | :--- |
| Classical Guitar | Violin | Renaissance Lute (8-Course) |
| Electric Guitar | Viola | Baroque Theorbo (14-Course) |
| Steel-String Acoustic (Dreadnought) | Cello | Arpeggione (Bowed Guitar-Cello) |
| Electric Bass (4-String) | Double Bass | Concert Zither (32-String) |
| 12-String Guitar | | |
| Banjo (5-String) | | |
| Mandolin (8-String) | | |
| Ukulele | | |

---

## 📦 Installation

### Method 1: Blender Extensions (Recommended)
1. Download the latest `luthier_parametric.zip` from the [Releases](../../releases) page (or install directly from **Extensions** inside Blender).
2. Drag and drop the `.zip` file directly into the Blender 4.2+ window and click **OK**.

### Method 2: Manual Installation
1. Open Blender and go to **Edit > Preferences > Get Extensions** (or **Add-ons**).
2. Click the drop-down arrow in the top-right corner and select **Install from Disk...**
3. Select `luthier_parametric.zip` and enable **Luthier Parametric**.

---

## 🚀 Quick Start

* **Multi-Neck & Full Control:** Press `N` in the 3D Viewport, open the **Luthier** tab, select a preset (or add multiple string groups), and click **Generate Instrument**.
* **Quick Live Add:** Press `Shift + A` in the 3D Viewport → **Mesh > String Instrument Neck (Luthier)** and tweak parameters live in the bottom-left F9 panel.

---

## 📄 License

This project is licensed under the **GNU General Public License v3.0 (GPL-3.0-or-later)** — see the [LICENSE](LICENSE) file for details.
