![A tilted polygon before and after Unify3DPolygon connects its three holes to the outer contour. Orange lines show the bridges and red arrows show the surface normal.](pictures/banner.png)

# Unify 3D polygon
A header-only file providing a template-based solution for unifying a three-dimensional non-complex polygon with its interior polygons (holes) into one single polygon. Every hole is connected through a bridge, which is useful before triangulation and other algorithms that expect a polygon without holes. This solution is self-contained and does not rely on external libraries, with the only dependency being the C++ standard library.

### Compatibility and Dependencies
- C++17 or later
- Standard Template Library (STL)

### Supported polygons
The solution works for all kinds of 3D non-complex polygons, concave or convex, open or closed.

- The polygon and its holes must lie in the same plane. The plane can have any orientation in 3D.
- Holes can run in either direction. By default, `unify` and `unifyContours` reverse any hole that runs in the same direction as the exterior.
- A hole inside another hole is left out.
- No new vertices are produced. The unified polygon has the vertices it was given, plus two for each hole, since a bridge visits both of its end points twice.

### OS Support
- Windows
- Linux
- macOS

### Usage
Copy `UnifyPolygon.h` to your project and include the file.

```cpp
#include <iostream>
#include "UnifyPolygon.h"

int main()
{
	// The exterior polygon
	std::vector<unify::Point> exterior;

	exterior.emplace_back(0.0f, 0.0f, 0.0f);
	exterior.emplace_back(10.0f, 0.0f, 0.0f);
	exterior.emplace_back(10.0f, 10.0f, 0.0f);
	exterior.emplace_back(0.0f, 10.0f, 0.0f);

	// The interior polygon
	std::vector<unify::Point> hole;

	hole.emplace_back(4.0f, 4.0f, 0.0f);
	hole.emplace_back(4.0f, 6.0f, 0.0f);
	hole.emplace_back(6.0f, 6.0f, 0.0f);
	hole.emplace_back(6.0f, 4.0f, 0.0f);

	const std::vector<std::vector<unify::Point>> interior = { hole };

	const auto polygon = unify::unify(exterior, interior);

	for (const auto& p : polygon)
		std::cout << p.x << " " << p.y << " " << p.z << "\n";

	return 0;
}
```

The unified polygon starts in the exterior, walks the bridge to the hole, goes around the hole, walks the bridge back and finishes the exterior:

```
0 0 0
4 4 0
4 6 0
6 6 0
6 4 0
4 4 0
0 0 0
10 0 0
10 10 0
0 10 0
```

`unify::unify` expects at least one hole, and throws `std::runtime_error` when the exterior polygon or the list of holes is empty.

The functions are templates, so your own point type can be used instead of `unify::Point`. It needs public `x`, `y` and `z` members of type `float` or `double`, and must be constructible from three of them, like `struct Vec3 { float x, y, z; };`.

`unify::unifyContours` returns the unified polygon as indices into a list of points instead, which avoids the duplicated points. It takes over the polygons it is given and leaves them empty.

Both functions take an optional last argument, `bool checkWindings = true`. If all holes already run opposite to the exterior, pass `false` to skip the check for that call.

```cpp
const auto polygon = unify::unify(exterior, interior, false);
```

To supply a normal, call `unify::unifyContours(exterior, interior, normal)` and optionally pass `false` after the normal. For automatic normal calculation with the default check, call `unify::unifyContours(exterior, interior)`. An empty `{}` as the third argument can select the `bool` overload and disable the check.

## Practical example (triangulate a plate with 50 holes)
A triangulation routine expects one polygon without holes. That is what `unify` returns, so the unified polygon can be passed straight on to [Triangulate3DPolygon](https://github.com/StefanJohnsen/Triangulate3DPolygon), which triangulates a 3D polygon by cutting ears.

![A plate with 50 holes, before and after unify](pictures/pic-01.png)
*A plate with 50 holes, before and after `unify`. The 51 polygons become one polygon, where every hole is connected through a bridge that is walked once in each direction.*

The plate in the picture above is used as the test.

- [plate.obj](test/plate.obj) — a plate with 50 holes, where the first face is the exterior polygon and the other 50 faces are its holes

Download/copy plate.obj to a location on your machine (e.g. C:\temp\plate.obj) and run the example below. The file is read with [WavefrontOBJ](https://github.com/StefanJohnsen/WavefrontOBJ).

```cpp
#include <iostream>
#include "WavefrontOBJ.h"
#include "UnifyPolygon.h"
#include "TriangulatePolygon.h"

static std::string file = R"(C:\temp\plate.obj)";

using Point = triangulate::Point;

int main()
{
	std::vector<std::vector<Point>> polygons;

	if (obj::loadPolygons(file, polygons) < 2)
		return 1;

	// The first polygon is the exterior, the others are its holes
	const std::vector<Point> exterior = polygons.front();
	const std::vector<std::vector<Point>> interior(polygons.begin() + 1, polygons.end());

	const auto polygon = unify::unify(exterior, interior);

	std::cout << "Polygon with " << interior.size() << " holes unified into " << polygon.size() << " points." << std::endl;

	const auto triangles = triangulate::triangulate(polygon);

	std::cout << "Polygon triangulated into " << triangles.size() << " triangles." << std::endl;

	return 0;
}
```
Output:
```
Polygon with 50 holes unified into 527 points.
Polygon triangulated into 525 triangles.
```

A polygon with `n` points is cut into `n - 2` triangles, so the 527 points of the unified plate give 525 triangles. Together they cover the plate exactly and leave every hole open.

![The unified plate triangulated into 525 triangles](pictures/pic-02.png)
*The unified plate triangulated into 525 triangles. A bridge has no area, so it is left as an edge between two triangles.*

Both headers are given the same point type, here `triangulate::Point`. A point type of your own works as well. `unify::Point` can not be passed to `triangulate::triangulate`, since the two namespaces hold helper functions with the same names and the calls become ambiguous.

## Tests

Select a close-up to see the full triangulation in the [test guide](test/README.md).

<p align="center">
  <a href="test/README.md#the-plate-at-four-scales"><img src="pictures/test-plate.png" width="23%" alt="Triangles around the plate's circular and slotted holes" title="Plate · 525 triangles"></a>
  <a href="test/README.md#labyrinth-seal"><img src="pictures/test-seal.png" width="23%" alt="Triangles around the central square of the labyrinth seal" title="Labyrinth seal · 680 triangles"></a>
  <a href="test/README.md#tube-sheets"><img src="pictures/test-tube-sheet.png" width="23%" alt="Triangles between the bores of the tilted tube sheet" title="Tilted tube sheet · 3,586 triangles"></a>
  <a href="test/README.md#from-bridges-to-triangles"><img src="pictures/test-gear.png" width="23%" alt="Triangles between the gear's seven-pointed stars" title="Gear · 4,288 triangles"></a>
</p>

The [default tests](test/README.md#run-the-tests) need only a C++17 compiler and the standard library. [View results](test/README.md#results).

## Geometry and precision

[Robust calculations for 3D polygons](math/README.md) explains how the code handles rounding, thin faces and nearly parallel lines. Explore the [illustrated examples](math/Examples.md), rotate them in the [offline viewer](math/Explore.html) or [run the 58 math tests](math/README.md#run-the-math-tests).

## Orientation in 3D

Use `turn(p, u, normal, q)` for a line through `p` with direction `u`. When you have both endpoints, use `turnOnLine(a, b, normal, q)` to keep the original coordinates available if rounding affects `b - a`.

Both functions return `Left`, `Right` or `NoTurn`. With a unit normal and points in the same plane, the default tolerance is a perpendicular distance of `1e-6` in model units. Pass `0.0` as the last argument to test the sign alone.

The fast calculation uses `double` and estimates roundoff in both the determinant and the distance limit. When roundoff could change the answer, the test recomputes the 3D determinant and, if needed, the distance comparison using floating-point expansions. This C++17 adaptation uses `std::fma` to recover product errors. Use finite coordinates, round-to-nearest arithmetic and no fast-math optimizations. Extreme differences in scale can still cause underflow.

The expansion arithmetic is adapted from Jonathan Richard Shewchuk's public-domain [predicates.c](https://www.cs.cmu.edu/afs/cs/project/quake/public/code/predicates.c). See his [original implementation notes](https://www.cs.cmu.edu/~quake/robust.html) and [Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates](https://people.eecs.berkeley.edu/~jrs/papers/robustr.pdf) (1997).

## References
The following sources have been utilized in the development of this solution.

[Paul Bourke: The shortest line between two lines in 3D](https://paulbourke.net/geometry/pointlineplane/)

[OpenGL Wiki: Calculating a Surface Normal - Newell's Method](https://www.khronos.org/opengl/wiki/Calculating_a_Surface_Normal)

## License
This software is released under the MIT License terms.
