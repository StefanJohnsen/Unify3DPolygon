# Unify 3D polygon tests

**57 contour tests and 59 [math tests](../math/README.md) passed** on Windows with MSVC in C++17 mode, including the optional triangulation and stress tests. [Run the tests](#run-the-tests) · [Results](#results) · [Triangulated gear](#from-bridges-to-triangles)

## A gear with 241 holes

Start at the rim and follow the orange bridges towards the centre. The route visits 240 seven-pointed stars and one toothed opening, then returns to the rim. The test checks that every original edge survives and that the route follows each bridge once in each direction.

![The 128-tooth gear before and after unification, with an enlarged view of the route between the stars](pictures/gear.png)
*Blue lines trace the original contours. The arrows in the close-up separate the two directions of each bridge. In the polygon they lie exactly on top of each other.*

## Results

[UnifyPolygonTests.cpp](UnifyPolygonTests.cpp) tests [UnifyPolygon.h](../UnifyPolygon.h) using [plate.obj](plate.obj) and models built in memory. Each bridge adds two visits to existing vertices. For example, the gear has 3,808 distinct vertices and the returned polygon has 3,808 + 2 × 241 = 4,290 entries.

| Model | Holes | Vertices in the input | Entries in the result |
| --- | ---: | ---: | ---: |
| [U-shaped hole](#eight-starting-points) | 1 | 17 | 19 |
| [Labyrinth seal](#labyrinth-seal) | 49 | 584 | 682 |
| [Plate](#the-plate-at-four-scales) | 50 | 427 | 527 |
| [Gear](#a-gear-with-241-holes) | 241 | 3,808 | 4,290 |
| [Tilted tube sheet](#tube-sheets) | 256 | 3,076 | 3,588 |
| [Maze](#maze) | 330 | 1,452 | 2,112 |
| [Tube sheet stress test](#tube-sheets) | 1,024 | 12,292 | 14,340 |

The polygon checks cover vertex count, signed area, crossing edges, vertices inside other edges and the total turning angle. For the gear, seal, maze and tube sheets, the tests also match each directed edge to its original XYZ endpoints. Different bridge routes can pass the same checks.

## Run the tests

The [math suite](../math/README.md#run-the-math-tests) is a separate executable. Run it from the repository root. The commands and counts below apply to `UnifyPolygonTests.cpp` only.

The default suite needs a C++17 compiler and the standard library. Start in the [repository root](../README.md).

**Windows · Visual Studio Developer PowerShell**

```powershell
Set-Location test
cl /std:c++17 /EHsc /O2 UnifyPolygonTests.cpp
.\UnifyPolygonTests.exe
```

**Linux or macOS**

```sh
cd test
c++ -std=c++17 -O2 UnifyPolygonTests.cpp -o UnifyPolygonTests
./UnifyPolygonTests
```

To include the **stress test**, run `.\UnifyPolygonTests.exe --stress` on Windows or `./UnifyPolygonTests --stress` on Linux or macOS.

To include **triangulation**, place [Triangulate3DPolygon](https://github.com/StefanJohnsen/Triangulate3DPolygon) beside this repository and add `/I../..` to the MSVC command or `-I../..` to the C++ command above. The test uses `Triangulate3DPolygon/TriangulatePolygon.h` when the compiler can find it. Otherwise it prints `SKIP` for that one test.

| MSVC build | Default run | With `--stress` |
| --- | ---: | ---: |
| Standard library only | 55 passed | 56 passed |
| With Triangulate3DPolygon | 56 passed | 57 passed |

The optional test triangulates the plate at its original scale and checks both the triangle count and the sum of the triangle areas. The colour illustrations below show additional triangulations made for this guide.

For the [tube sheets](#tube-sheets) and [maze](#maze), a separate ear-clipping pass kept the vertex order from `unify` and called `triangulate::isEar` directly. The resulting meshes preserve the area and every contour edge. Each bridge is shared by two triangles.

## From bridges to triangles

The gear splits into **4,288 triangles**. In this illustration, all 241 bridges become shared edges between pairs of triangles. The sum of the triangle areas matches the area of the gear to within 0.000001 square units.

![Gear triangulated into 4,288 coloured triangles, with the star-shaped holes open and the bridge edges highlighted](pictures/gear-triangulated.png)
*The enlarged region matches the first figure. The colours distinguish neighbouring triangles.*

## Eight starting points

The U-shaped hole has eight vertices. Each run starts the list at a different vertex and keeps the order around the hole. All eight runs returned the same sequence of 19 vertices and an area of **8,888 square units**.

![Two starting vertices marked on the same U-shaped hole and the resulting polygon with its bridge in the lower left](pictures/start-vertex.png)
*The black dot marks the first vertex in the input. The orange line in the result connects the U to the exterior.*

## The plate at four scales

The plate keeps all 50 holes at scales of `1`, `0.001`, `0.0003` and `0.0001`. Three more tests put it in the XZ plane, in the YZ plane and at an angle to all three axes. The tests run `unify` in 3D before projecting the result back into the plane of the plate for measurement.

![The smallest copy of the plate with 50 bridges and 525 triangles, with a detail of the triangle edges along the bridges](pictures/crossing.png)
*Scaling the width and height by 0.0001 scales the area by 0.00000001. The bridge count stays at 50.*

## Tube sheets

The smaller sheet has 16 × 16 bores. The test tilts the sheet and moves one corner to (1,000,000, −1,000,000, 500,000). The stress test doubles the number of rows and columns, giving **1,024 bores**.

![Tilted and flat tube sheets with two successive enlargements showing a bridge across a gap of one eighth of a unit](pictures/tilted.png)
*Each bore has 12 vertices. The last panel shows the gap between two bores in the same row.*

![Triangulated tube sheets with an enlarged XY projection of the tilted sheet and two close-ups of the flat sheet](pictures/tube-sheets-triangulated.png)
*The tilted sheet contains **3,586 triangles** and the flat sheet contains **14,338**. The last panel shows two triangles meeting along the same 1/8-unit bridge as above.*

## Labyrinth seal

Each of the 48 slots wraps around the square at the centre. Alternating the openings keeps the square accessible. The test repeats the model with the opening reduced from 1 unit to 1/32 of a unit. Both runs connect all 49 holes.

![Square labyrinth seal with a close-up of the bridges leading to the central opening](pictures/seal.png)
*The close-up shows the wider openings. The bridge to the square fits through the innermost slot.*

![Triangulated labyrinth seal with the two opening widths shown at the same scale and an enlarged view of the narrowest passage](pictures/seal-triangulated.png)
*Triangulate3DPolygon produces **680 triangles** for each seal. The last panel shows the two thin triangles that fill the 1/32-unit opening beside the central square.*

## Maze

The 32 walls alternate between the top and bottom of the maze. Each of the 33 channels holds ten rectangular holes. The closest wall is only 1/32 of a unit from the edge of a hole.

![Maze with an enlarged view of the clearance beside a wall and the short bridge between two holes](pictures/maze.png)
*The bridge in the last panel spans 1/16 of a unit, twice the clearance beside the wall.*

![Maze triangulated around 330 rectangular holes, with details of a turn and the shared edge between two triangles](pictures/maze-triangulated.png)
*The maze splits into **2,110 triangles**. The close-ups show the broad turn at the end of a wall and the narrow strip between two holes.*

## Other checks

The winding tests use two holes that run in opposite directions. Reversing the exterior changes the signed area from 92 to −92. Separate tests verify that passing `false` for `checkWindings` affects only that call and that a second pass preserves the winding of any remaining holes.

The suite also covers closed contours, holes inside holes, small divisors, short edges, nearly parallel segments and thin polygons. The normal tests compare the automatic normal with scaled and reversed normals supplied by the caller.

The [math tests](../math/MathTests.cpp) start each thin polygon at every vertex and check both windings. Inserting a midpoint on a straight edge must preserve the area vector, even when individual products in Newell's sum exceed the range of `double`.

## Test your own contours

Run `.\UnifyPolygonTests.exe --obj "path\to\plate.obj"` or `./UnifyPolygonTests --obj path/to/plate.obj`. You can pass multiple files or directories. The program searches directories recursively and runs these cases separately from the bundled tests.

Use [plate.obj](plate.obj) as the format example. Each `v` line gives an XYZ position. The first `f` line describes the exterior and each following face describes one hole. Holes can run in either direction. Use positive, one-based vertex indices. All contours must lie in the same plane.
