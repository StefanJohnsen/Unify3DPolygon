# Unify 3D polygon

Unify3DPolygon is a header-only file offering a template-based solution for unify three-dimensional, non-complex polygon containing interior polygons. This solution is self-contained, requiring no external libraries except for the inclusion of `<vector>` and `<cmath>`.

### Compatibility and Dependencies
- C++ 11 Standard and above
- Standard Template Library (STL)

### Supported polygons
The solution works for all kinds of 3D non-complex polygons, concave or convex, open or closed. The routine does not produce new vertices to triangulate the polygon.

### OS Support
- Windows
- Linux
- macOS

## Usage
Copy `UnifyPolygon.h` to your project and include the file.
  
## References
The following sources have been utilized in the development of this solution.

[Paul Bourke: The shortest line between two lines in 3D](https://paulbourke.net/geometry/pointlineplane/)

[OpenGL Wiki: Calculating a Surface Normal - Newell's Method](https://www.khronos.org/opengl/wiki/Calculating_a_Surface_Normal)

## License
This software is released under the MIT License terms.
