// Build and run from the test directory.
// cl /std:c++17 /EHsc /O2 UnifyPolygonTests.cpp
// Add /I..\.. to include the triangulation test when Triangulate3DPolygon is a sibling repository.
// UnifyPolygonTests --obj <file or directory> ... runs local contour cases separately.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <istream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "../UnifyPolygon.h"

#if __has_include(<Triangulate3DPolygon/TriangulatePolygon.h>)
#include <Triangulate3DPolygon/TriangulatePolygon.h>
#endif

namespace fs = std::filesystem;
using std::runtime_error;
using std::size_t;
using std::string;
using std::to_string;
using std::vector;
using unify::Point;
using unify::TurnDirection;
using unify::Vector;
using Polygon = vector<Point>;
using Holes = vector<Polygon>;

static constexpr double pi = 3.14159265358979323846;

// External 3D contours are projected into their own plane before these checks.
template <typename P>
static double turnXY(const P& a, const P& b, const P& c)
{
    return (static_cast<double>(b.x) - a.x) * (static_cast<double>(c.y) - a.y) -
           (static_cast<double>(b.y) - a.y) * (static_cast<double>(c.x) - a.x);
}

static double areaXY(const Polygon& polygon)
{
    double area = 0;

    for (size_t i = 2; i < polygon.size(); ++i)
        area += turnXY(polygon.front(), polygon[i - 1], polygon[i]) / 2;

    return area;
}

static double indexedAreaXY(const std::pair<vector<std::uint32_t>, Polygon>& contours)
{
    const auto& [indices, points] = contours;

    Polygon polygon;
    polygon.reserve(indices.size());

    for (const auto index : indices)
        polygon.push_back(points.at(index));

    return areaXY(polygon);
}

static bool insideEdge(const Point& p, const Point& a, const Point& b)
{
    // Called only for collinear points. The endpoints themselves may be shared.
    if (a.x != b.x)
        return std::min(a.x, b.x) < p.x && p.x < std::max(a.x, b.x);

    return std::min(a.y, b.y) < p.y && p.y < std::max(a.y, b.y);
}

static void checkPolygon(const Polygon& polygon, size_t expectedSize, double expectedAreaXY)
{
    if (polygon.size() != expectedSize)
        throw runtime_error("Expected " + to_string(expectedSize) + " points, got " + to_string(polygon.size()));

    const double area = areaXY(polygon);

    if (!std::isfinite(area) || std::abs(area - expectedAreaXY) > std::abs(expectedAreaXY) * 1e-6)
        throw runtime_error("Expected signed XY area " + to_string(expectedAreaXY) + ", got " + to_string(area));

    double angle = 0;

    for (size_t i = 0; i < polygon.size(); ++i)
    {
        const auto& a = polygon[i];
        const auto& b = polygon[(i + 1) % polygon.size()];
        const auto& next = polygon[(i + 2) % polygon.size()];

        const double dot = (static_cast<double>(b.x) - a.x) * (static_cast<double>(next.x) - b.x) +
                           (static_cast<double>(b.y) - a.y) * (static_cast<double>(next.y) - b.y);
        angle += std::atan2(turnXY(a, b, next), dot);

        for (size_t j = i + 1; j < polygon.size(); ++j)
        {
            const auto& c = polygon[j];
            const auto& d = polygon[(j + 1) % polygon.size()];

            if (std::max(a.x, b.x) < std::min(c.x, d.x) || std::min(a.x, b.x) > std::max(c.x, d.x) ||
                std::max(a.y, b.y) < std::min(c.y, d.y) || std::min(a.y, b.y) > std::max(c.y, d.y))
                continue;

            const double ac = turnXY(a, b, c);
            const double ad = turnXY(a, b, d);
            const double ca = turnXY(c, d, a);
            const double cb = turnXY(c, d, b);

            if (ac * ad < 0 && ca * cb < 0)
                throw runtime_error("Edges " + to_string(i) + " and " + to_string(j) + " cross");

            if ((ac == 0 && insideEdge(c, a, b)) || (ad == 0 && insideEdge(d, a, b)) ||
                (ca == 0 && insideEdge(a, c, d)) || (cb == 0 && insideEdge(b, c, d)))
                throw runtime_error("Vertex inside another edge at edges " + to_string(i) + " and " + to_string(j));
        }
    }

    // Taking a bridge in the wrong sector can add a full turn without changing the area.
    const double turns = angle / (2 * pi);

    if (std::abs(turns - std::copysign(1.0, area)) > 1e-6)
        throw runtime_error("Wrong winding at a shared vertex, total turns " + to_string(turns));
}

// The generated contours are open, disjoint and have no nested holes.
static void checkContours(const Polygon& exterior, const Holes& holes)
{
    size_t count = exterior.size() + 2 * holes.size();
    double area = areaXY(exterior);

    for (const auto& hole : holes)
    {
        count += hole.size();
        area += areaXY(hole);
    }

    const auto polygon = unify::unify(exterior, holes);
    checkPolygon(polygon, count, area);

    if (!unify::clockwiseOriented(polygon, unify::normalPolygon(exterior)))
        throw runtime_error("The unified polygon changed the exterior winding");

    // Original coordinates must be copied exactly, including Z.
    using Vertex = std::array<double, 3>;
    using Edge = std::pair<Vertex, Vertex>;
    std::set<Edge> edges;

    const auto edge = [](const Polygon& contour, size_t i) -> Edge
    {
        const auto& a = contour[i];
        const auto& b = contour[(i + 1) % contour.size()];
        return {{a.x, a.y, a.z}, {b.x, b.y, b.z}};
    };

    for (size_t i = 0; i < polygon.size(); ++i)
    {
        if (!edges.insert(edge(polygon, i)).second)
            throw runtime_error("Repeated directed edge at " + to_string(i));
    }

    const auto removeContour = [&](const Polygon& contour)
    {
        for (size_t i = 0; i < contour.size(); ++i)
        {
            if (!edges.erase(edge(contour, i)))
                throw runtime_error("Missing input edge at " + to_string(i));
        }
    };

    removeContour(exterior);

    for (const auto& hole : holes)
        removeContour(hole);

    for (const auto& [a, b] : edges)
    {
        if (a == b || edges.count({b, a}) == 0)
            throw runtime_error("Invalid return edge for bridge");
    }
}

// Contour OBJ files use vertex indices only. The first face is the exterior.
static std::pair<Polygon, Holes> readContours(const fs::path& file, double scale = 1.0)
{
    std::ifstream input(file);

    if (!input)
        throw runtime_error("Cannot open OBJ file");

    Polygon points;
    Polygon exterior;
    Holes holes;
    string line;

    while (std::getline(input, line))
    {
        std::istringstream stream(line);
        string tag;
        stream >> tag;

        if (tag == "v")
        {
            Point p;

            if (!(stream >> p.x >> p.y >> p.z) || !std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
                throw runtime_error("Invalid OBJ vertex");

            points.emplace_back(p.x * scale, p.y * scale, p.z * scale);
        }
        else if (tag == "f")
        {
            auto& face = exterior.empty() ? exterior : holes.emplace_back();

            while (stream >> std::ws && !stream.eof() && stream.peek() != '#')
            {
                size_t index;

                if (!(stream >> index) || index == 0 || index > points.size())
                    throw runtime_error("Expected a positive OBJ vertex index");

                face.push_back(points[index - 1]);
            }

            if (face.size() > 1 && unify::equal(face.front(), face.back()))
                face.pop_back();

            if (face.size() < 3)
                throw runtime_error("OBJ face has fewer than three vertices");
        }
    }

    if (input.bad() || holes.empty())
        throw runtime_error("Expected an exterior face and at least one hole");

    return {std::move(exterior), std::move(holes)};
}

static constexpr double plateArea = 650464.713919;

static std::pair<Polygon, Holes> readPlate(double scale)
{
    const auto file = fs::exists("plate.obj") ? "plate.obj" : "test/plate.obj";
    auto [exterior, holes] = readContours(file, scale);

    size_t count = exterior.size();

    for (const auto& hole : holes)
        count += hole.size();

    if (holes.size() != 50 || count != 427)
        throw runtime_error("Expected a plate with 427 vertices and 50 holes");

    return {std::move(exterior), std::move(holes)};
}

static void checkRotatedPlate(const Point& u, const Point& v)
{
    auto [exterior, holes] = readPlate(1.0);

    const auto rotate = [&](Polygon& contour)
    {
        for (auto& p : contour)
            p = {p.x * u.x + p.y * v.x, p.x * u.y + p.y * v.y, p.x * u.z + p.y * v.z};
    };

    rotate(exterior);

    for (auto& hole : holes)
        rotate(hole);

    // Only undo the rotation after unifying the contours in 3D.
    auto polygon = unify::unify(exterior, holes);

    for (auto& p : polygon)
        p = {unify::dot(p, u), unify::dot(p, v), 0.0};

    checkPolygon(polygon, 527, -plateArea);
}

static bool insideXY(const Polygon& contour, const Point& p)
{
    bool inside = false;

    for (size_t i = 0; i < contour.size(); ++i)
    {
        const auto& a = contour[i];
        const auto& b = contour[(i + 1) % contour.size()];

        if ((a.y > p.y) == (b.y > p.y))
            continue;

        const double side = turnXY(a, b, p);

        if (b.y > a.y ? side > 0 : side < 0)
            inside = !inside;
    }

    return inside;
}

static bool nested(const Polygon& hole, const Holes& holes)
{
    for (const auto& other : holes)
    {
        if (&other == &hole)
            continue;

        const auto inside = [&](const Point& p)
        {
            return insideXY(other, p);
        };

        if (std::all_of(hole.begin(), hole.end(), inside))
            return true;
    }

    return false;
}

static void checkObj(const fs::path& file)
{
    auto [exterior, holes] = readContours(file);
    std::cout << holes.size() << " holes  ";
    std::cout.flush();

    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    auto polygon = unify::unify(exterior, holes);
    const auto seconds = std::chrono::duration<double>(Clock::now() - start).count();
    std::cout << polygon.size() << " points  " << seconds << " s in unify  ";

    // Keep the original coordinates for unify. Measure relative to the first vertex
    // to retain precision on tilted facets far from the origin.
    const auto origin = exterior.front();
    const auto normal = unify::normalPolygon(exterior);

    const auto u = unify::normalize(unify::orthogonal(normal));
    const auto v = unify::cross(normal, u);

    const auto project = [&](Polygon& contour)
    {
        for (auto& p : contour)
        {
            const auto d = unify::subtract(p, origin);
            p = {unify::dot(d, u), unify::dot(d, v), 0.0};
        }
    };

    project(exterior);
    project(polygon);

    for (auto& hole : holes)
        project(hole);

    size_t count = exterior.size();
    const double outside = areaXY(exterior);
    double area = std::abs(outside);

    for (const auto& hole : holes)
    {
        if (nested(hole, holes))
            continue;

        count += hole.size() + 2;
        area -= std::abs(areaXY(hole));
    }

    if (area <= 0)
        throw runtime_error("Non-positive area after subtracting holes");

    checkPolygon(polygon, count, std::copysign(area, outside));
}

static vector<fs::path> contourFiles(const fs::path& source)
{
    if (fs::is_regular_file(source))
        return {source};

    vector<fs::path> files;

    for (const auto& entry : fs::recursive_directory_iterator(source))
    {
        const auto ext = entry.path().extension();

        if ((ext == ".obj" || ext == ".OBJ") && entry.is_regular_file())
            files.push_back(entry.path());
    }

    if (files.empty())
        throw runtime_error("No OBJ files in " + source.string());

    std::sort(files.begin(), files.end());
    return files;
}

static std::pair<Polygon, Holes> tubeSheet(size_t side)
{
    // Twelve points on a circle of radius 5. The gap between adjacent bores is 1/8.
    const Polygon bore = {{5, 0, 0}, {4, -3, 0}, {3, -4, 0}, {0, -5, 0}, {-3, -4, 0}, {-4, -3, 0},
                          {-5, 0, 0}, {-4, 3, 0}, {-3, 4, 0}, {0, 5, 0}, {3, 4, 0}, {4, 3, 0}};

    constexpr double pitch = 10.125;
    const double width = static_cast<double>(side) * pitch;
    Polygon exterior = {{0, 0, 0}, {width, 0, 0}, {width, width, 0}, {0, width, 0}};

    Holes holes;
    holes.reserve(side * side);

    for (size_t row = 0; row < side; ++row)
    {
        for (size_t column = 0; column < side; ++column)
        {
            auto& hole = holes.emplace_back(bore);

            for (auto& p : hole)
            {
                p.x += (static_cast<double>(column) + 0.5) * pitch;
                p.y += (static_cast<double>(row) + 0.5) * pitch;
            }
        }
    }

    return {std::move(exterior), std::move(holes)};
}

static void tilt(Polygon& polygon)
{
    // Orthogonal axes of length 3 keep the 1/16 grid exact even at this offset.
    for (auto& p : polygon)
        p = {1000000.0 + p.x - 2 * p.y, -1000000.0 + 2 * p.x - p.y, 500000.0 + 2 * p.x + 2 * p.y};
}

static void checkMaze()
{
    // Alternating cuts leave just four units to get around the tip of each wall.
    Polygon exterior = {{0, 0, 0}};

    for (double x = 10; x < 330; x += 20)
        exterior.insert(exterior.end(), {{x - 2, 0, 0}, {x - 2, 96, 0}, {x + 2, 96, 0}, {x + 2, 0, 0}});

    exterior.insert(exterior.end(), {{330, 0, 0}, {330, 100, 0}});

    for (double x = 320; x > 0; x -= 20)
        exterior.insert(exterior.end(), {{x + 2, 100, 0}, {x + 2, 4, 0}, {x - 2, 4, 0}, {x - 2, 100, 0}});

    exterior.emplace_back(0.0, 100.0, 0.0);

    Holes holes;
    holes.reserve(330);

    for (double x = 5; x < 330; x += 10)
    {
        for (double y = 5; y < 100; y += 10)
        {
            constexpr double w = 2.96875;
            constexpr double h = 4.96875;
            holes.push_back({{x - w, y - h, 0}, {x - w, y + h, 0}, {x + w, y + h, 0}, {x + w, y - h, 0}});
        }
    }

    checkContours(exterior, holes);
}

static void checkSeal(double gap)
{
    // The centre bore is reachable through every C-shaped slot, never inside one.
    const Polygon exterior = {{-100, -100, 0}, {100, -100, 0}, {100, 100, 0}, {-100, 100, 0}};

    Holes holes = {{{-1, -1, 0}, {-1, 1, 0}, {1, 1, 0}, {1, -1, 0}}};
    holes.reserve(49);

    for (size_t i = 0; i < 48; ++i)
    {
        const double r = 3 + 2 * static_cast<double>(i);
        const double s = r - 1;
        const double g = gap / 2;

        Polygon slot = {{r, -g, 0}, {r, -r, 0}, {-r, -r, 0}, {-r, r, 0}, {r, r, 0}, {r, g, 0},
                        {s, g, 0}, {s, s, 0}, {-s, s, 0}, {-s, -s, 0}, {s, -s, 0}, {s, -g, 0}};

        if (i % 2 == 1)
        {
            for (auto& p : slot)
            {
                p.x = -p.x;
                p.y = -p.y;
            }
        }

        holes.push_back(std::move(slot));
    }

    checkContours(exterior, holes);
}

static Polygon gear(double x, double y, double root, double tip, size_t teeth)
{
    Polygon polygon;
    polygon.reserve(2 * teeth);

    for (size_t i = 0; i < 2 * teeth; ++i)
    {
        const double angle = pi * static_cast<double>(i) / static_cast<double>(teeth);
        const double radius = i % 2 == 0 ? root : tip;
        polygon.emplace_back(x + radius * std::cos(angle),
                             y + radius * std::sin(angle), 0.0);
    }

    return polygon;
}

static void checkGear()
{
    const auto exterior = gear(0, 0, 180, 200, 128);

    Holes holes;
    holes.reserve(241);
    holes.push_back(gear(0, 0, 50, 73, 96));

    for (size_t ring = 0; ring < 5; ++ring)
    {
        const size_t count = 32 + 8 * ring;
        const double radius = 84 + 20 * static_cast<double>(ring);

        for (size_t i = 0; i < count; ++i)
        {
            const double angle = 2 * pi * (static_cast<double>(i) + 0.5) / static_cast<double>(count);
            const double x = radius * std::cos(angle);
            const double y = radius * std::sin(angle);
            holes.push_back(gear(x, y, 3, 8, 7));
        }
    }

    for (auto& hole : holes)
        std::reverse(hole.begin(), hole.end());

    checkContours(exterior, holes);
}

static void checkTriangleArea(Polygon triangle, Point expected)
{
    for (int winding = 0; winding < 2; ++winding)
    {
        const auto area = unify::multiply(expected, -1.0);
        const auto normal = unify::zero(area, 0.0) ? Point{0, 0, 1} : unify::normalize(area);

        for (size_t i = 0; i < triangle.size(); ++i)
        {
            const auto cross = unify::triangleAreaVector(triangle[0], triangle[1], triangle[2]);

            if (!unify::equal(cross, expected, 0.0))
                throw runtime_error("Incorrect cross product at start vertex " + to_string(i));

            if (!unify::equal(unify::polygonAreaVector(triangle), area, 0.0))
                throw runtime_error("Incorrect triangle winding at start vertex " + to_string(i));

            triangle.push_back(triangle.front());

            if (!unify::equal(unify::polygonAreaVector(triangle), area, 0.0))
                throw runtime_error("Closing the triangle changed its area vector");

            if (!unify::equal(unify::normalPolygon(triangle), normal, 1e-12))
                throw runtime_error("Incorrect triangle normal at start vertex " + to_string(i));

            triangle.pop_back();
            std::rotate(triangle.begin(), triangle.begin() + 1, triangle.end());
        }

        std::reverse(triangle.begin(), triangle.end());
        expected = area;
    }
}

static void checkPolygonArea(Polygon polygon, Point expected)
{
    for (int winding = 0; winding < 2; ++winding)
    {
        const auto normal = unify::normalize(expected);

        for (size_t i = 0; i < polygon.size(); ++i)
        {
            if (!unify::equal(unify::polygonAreaVector(polygon), expected, 0.0))
                throw runtime_error("Incorrect polygon area vector at start vertex " + to_string(i));

            if (!unify::clockwiseOriented(polygon, normal))
                throw runtime_error("Incorrect polygon winding at start vertex " + to_string(i));

            polygon.push_back(polygon.front());

            if (!unify::equal(unify::polygonAreaVector(polygon), expected, 0.0))
                throw runtime_error("Closing the polygon changed its area vector");

            if (!unify::equal(unify::normalPolygon(polygon), normal, 1e-12))
                throw runtime_error("Incorrect polygon normal at start vertex " + to_string(i));

            polygon.pop_back();
            std::rotate(polygon.begin(), polygon.begin() + 1, polygon.end());
        }

        std::reverse(polygon.begin(), polygon.end());
        expected = unify::multiply(expected, -1.0);
    }
}

static void checkIntersection(Point a, Point b, Point c, Point d, const Point& normal, bool expected)
{
    for (int order = 0; order < 2; ++order)
    {
        for (const auto& n : {normal, unify::multiply(normal, -1.0)})
        {
            if (unify::lineIntersectLine(a, b, c, d, n) != expected ||
                unify::lineIntersectLine(b, a, c, d, n) != expected ||
                unify::lineIntersectLine(a, b, d, c, n) != expected ||
                unify::lineIntersectLine(b, a, d, c, n) != expected)
            {
                throw runtime_error(expected ? "Missed a segment intersection" : "Unexpected segment intersection");
            }
        }

        std::swap(a, c);
        std::swap(b, d);
    }
}

int main(int argc, char* argv[])
{
    const bool obj = argc >= 3 && string(argv[1]) == "--obj";

    if (argc > 1 && !obj && (argc != 2 || string(argv[1]) != "--stress"))
    {
        std::cerr << "Usage: UnifyPolygonTests [--stress | --obj <file or directory> ...]\n";
        return 2;
    }

    size_t failed = 0;
    size_t total = 0;

    const auto test = [&](const string& name, auto run)
    {
        ++total;

        try
        {
            run();
            std::cout << "PASS  " << name << '\n';
        }
        catch (const std::exception& error)
        {
            ++failed;
            std::cout << "FAIL  " << name << " - " << error.what() << '\n';
        }
    };

    if (obj)
    {
        for (int i = 2; i < argc; ++i)
        {
            try
            {
                for (const auto& file : contourFiles(argv[i]))
                {
                    test(file.string(), [&]
                    {
                        checkObj(file);
                    });
                }
            }
            catch (const std::exception& error)
            {
                std::cerr << error.what() << '\n';
                return 2;
            }
        }

        std::cout << total - failed << " passed, " << failed << " failed\n";
        return failed == 0 ? 0 : 1;
    }

    Polygon exterior = {{0, 0, 0}, {10, 0, 0}, {10, 10, 0}, {0, 10, 0}};
    Polygon hole = {{4, 4, 0}, {4, 6, 0}, {6, 6, 0}, {6, 4, 0}};

    test("README example", [&]
    {
        checkPolygon(unify::unify(exterior, {hole}), 10, 96);
    });

    test("Nested hole", [&]
    {
        const Polygon inner = {{4.5, 4.5, 0}, {4.5, 5.5, 0}, {5.5, 5.5, 0}, {5.5, 4.5, 0}};
        checkPolygon(unify::unify(exterior, {hole, inner}), 10, 96);
    });

    test("Closed contours", [=]() mutable
    {
        exterior.push_back(exterior.front());
        hole.push_back(hole.front());
        checkPolygon(unify::unify(exterior, {hole}), 10, 96);
    });

    test("Reversed winding", [=]() mutable
    {
        std::reverse(exterior.begin(), exterior.end());
        std::reverse(hole.begin(), hole.end());
        checkPolygon(unify::unify(exterior, {hole}), 10, -96);
    });

    test("Mixed hole winding in both exterior directions", [=]() mutable
    {
        const Polygon second = {{1, 1, 0}, {3, 1, 0}, {3, 3, 0}, {1, 3, 0}};
        const Holes holes{hole, second};
        checkPolygon(unify::unify(exterior, holes), 16, 92);

        std::reverse(exterior.begin(), exterior.end());
        checkPolygon(unify::unify(exterior, holes), 16, -92);

        if (areaXY(holes[0]) != -4 || areaXY(holes[1]) != 4)
            throw runtime_error("unify changed the input holes");
    });

    test("Skip hole winding correction for one call", [=]() mutable
    {
        checkPolygon(unify::unify(exterior, {hole}, false), 10, 96);

        // Matching winding adds the hole area when correction is disabled.
        std::reverse(hole.begin(), hole.end());

        if (areaXY(unify::unify(exterior, {hole}, false)) != 104)
            throw runtime_error("Unexpected hole winding correction");

        checkPolygon(unify::unify(exterior, {hole}), 10, 96);

        Holes holes{hole};

        if (indexedAreaXY(unify::unifyContours(exterior, holes, Point{0, 0, 1}, false)) != 104)
            throw runtime_error("Supplied normal enabled winding correction");
    });

    test("A second pass preserves the winding of a remaining hole", [=]() mutable
    {
        Holes holes{hole};
        unify::PolygonContours<> contours(exterior, holes, false);

        // Simulate a remaining hole with the same winding as the exterior.
        contours.polygons.push_back({{7, 1, 0}, {9, 1, 0}, {9, 3, 0}, {7, 3, 0}});

        if (indexedAreaXY(unify::unifyContours(contours)) != 100)
            throw runtime_error("Expected the remaining hole to add its signed area to 96");
    });

    test("Clockwise orientation from both sides of the plane", [=]() mutable
    {
        const Point normal{0, 0, 1};

        if (unify::clockwiseOriented(exterior, normal) || !unify::clockwiseOriented(hole, normal))
            throw runtime_error("Expected only the hole to be clockwise from positive Z");

        exterior.push_back(exterior.front());
        unify::makeClockwiseOrientation(exterior, normal);

        if (exterior.size() != 5 || !unify::equal(exterior.front(), exterior.back()) || areaXY(exterior) != -100)
            throw runtime_error("Expected a closed clockwise square");

        unify::makeClockwiseOrientation(exterior, normal);
        unify::makeClockwiseOrientation(hole, Point{0, 0, -2});

        if (areaXY(hole) != 4)
            throw runtime_error("Expected a clockwise hole from negative Z");

        checkPolygon(unify::unify(exterior, {hole}), 10, -96);
    });

    test("Zero projected area preserves the point order", []
    {
        const Polygon triangle = {{0, 0, 0}, {0, 1, 0}, {0, 0, 1}};

        for (auto polygon : {Polygon{}, Polygon{{0, 0, 0}, {1, 0, 0}}, triangle})
        {
            const Point normal{0, 0, 1};

            if (unify::clockwiseOriented(polygon, normal))
                throw runtime_error("Expected no clockwise winding");

            const auto original = polygon;
            unify::makeClockwiseOrientation(polygon, normal);

            for (size_t i = 0; i < original.size(); ++i)
            {
                if (!unify::equal(polygon.at(i), original[i]))
                    throw runtime_error("Unexpected change in point order");
            }
        }
    });

    test("Tilted plane", [=]() mutable
    {
        for (auto& p : exterior)
            p.z = p.x + p.y;

        for (auto& p : hole)
            p.z = p.x + p.y;

        const auto polygon = unify::unify(exterior, {hole});
        checkPolygon(polygon, 10, 96);

        for (const auto& p : polygon)
        {
            if (p.z != p.x + p.y)
                throw runtime_error("Point left the plane");
        }
    });

    test("Supplied normals preserve turn tolerance", [&]
    {
        const Point q{0, unify::epsilon / 2, 0};

        for (const double z : {4.0, -4.0, unify::epsilon / 2, -unify::epsilon / 2})
        {
            auto outside = exterior;
            Holes holes{hole};
            const unify::PolygonContours<Point> contours(outside, holes, Point{0, 0, z}, true);

            if (!unify::equal(contours.normal, Point{0, 0, -1}))
                throw runtime_error("Expected a unit normal aligned with the exterior");

            if (unify::turn(Point{}, Point{1, 0, 0}, contours.normal, q) != TurnDirection::NoTurn)
                throw runtime_error("Scaling the supplied normal changed the turn tolerance");
        }
    });

    test("Supplied and automatic normals on a tilted plane", [=]() mutable
    {
        tilt(exterior);
        tilt(hole);

        const auto normal = unify::normalPolygon(exterior);
        const auto expected = unify::unify(exterior, {hole});

        std::reverse(hole.begin(), hole.end());

        for (const double scale : {8.0, -8.0, unify::epsilon / 2})
        {
            auto outside = exterior;
            Holes holes{hole};
            const auto [indices, points] = unify::unifyContours(outside, holes, unify::multiply(normal, scale));

            if (indices.size() != expected.size())
                throw runtime_error("Supplied normal changed the vertex count");

            for (size_t i = 0; i < indices.size(); ++i)
            {
                if (!unify::equal(points.at(indices[i]), expected[i]))
                    throw runtime_error("Supplied normal changed the polygon at vertex " + to_string(i));
            }
        }
    });

    test("Reject a zero normal before consuming the contours", [&]
    {
        auto outside = exterior;
        Holes holes{hole};

        try
        {
            unify::unifyContours(outside, holes, Point{});
        }
        catch (const runtime_error& error)
        {
            if (string(error.what()) != "Normal not defined" || outside.empty() || holes.empty())
                throw;

            return;
        }

        throw runtime_error("Expected a zero normal to be rejected");
    });

    test("Divide by small nonzero factors", []
    {
        constexpr double e = unify::epsilon;

        for (const double factor : {e, -e, e / 2, -e / 2})
        {
            const Point v{factor, -2 * factor, 4 * factor};
            const auto result = unify::divide(v, factor);

            if (result.x != 1 || result.y != -2 || result.z != 4)
                throw runtime_error("Incorrect quotient for a small divisor");
        }
    });

    test("Divide rejects positive and negative zero", []
    {
        for (const double factor : {0.0, -0.0})
        {
            try
            {
                unify::divide(Point{1, 2, 3}, factor);
            }
            catch (const runtime_error&)
            {
                continue;
            }

            throw runtime_error("Expected division by zero to throw");
        }
    });

    test("Double precision at large coordinates", []
    {
        static_assert(std::is_same_v<decltype(Point::x), double>);

        constexpr double delta = 1.0 / 1024;
        const Point p{1000000, 1000000, 0};
        const Point q{1000000 + delta, 1000000, 0};

        if (unify::distance2(p, q) != delta * delta)
            throw runtime_error("Lost a small edge far from the origin");

        constexpr double scale = 1.0 + 1.0 / 33554432;
        const auto scaled = unify::multiply(Point{1, 0, 0}, scale);

        if (scaled.x != scale || unify::divide(scaled, scale).x != 1.0)
            throw runtime_error("Rounded a scale factor to float");
    });

    test("Length and distance when the squared length is out of range", []
    {
        for (const double scale : {1e-200, 1e-160, 1e200})
        {
            const Point p{3 * scale, 0, -4 * scale};
            const Point q{0, 0, -4 * scale};

            if (!unify::equal(unify::magnitude(p) / scale, 5.0, 2e-15))
                throw runtime_error("Lost the length of a scaled 3-4-5 triangle");

            if (!unify::equal(unify::distance(Point{p.x, 0, 0}, q) / scale, 5.0, 2e-15))
                throw runtime_error("Lost the distance between scaled points");

            if (!unify::equal(unify::normalize(p), Point{0.6, 0, -0.8}, 1e-15))
                throw runtime_error("Scaling a vector changed its direction");
        }
    });

    test("Distance beyond the range of the input coordinates", []
    {
        struct Position32
        {
            float x, y, z;
        };

        constexpr float largest = (std::numeric_limits<float>::max)();
        const Position32 a{-largest, 0, 0}, b{largest, 0, 0};

        if (unify::distance(a, b) != 2.0 * largest)
            throw runtime_error("The coordinate difference must be computed in double");
    });

    test("Normalize a vector whose length exceeds double range", []
    {
        constexpr double largest = (std::numeric_limits<double>::max)();
        const Vector v{largest, -largest, 0};
        const double component = std::sqrt(0.5);

        if (unify::magnitude(largest, 0, 0) != largest || !std::isinf(unify::magnitude(v)))
            throw runtime_error("Incorrect length near the largest double");

        if (!unify::equal(unify::normalize(v), Vector{component, -component, 0}, 1e-15))
            throw runtime_error("Expected a unit vector even when the length overflows");
    });

    test("Normalize the smallest nonzero components", []
    {
        constexpr double smallest = std::numeric_limits<double>::denorm_min();
        const Point v{0, smallest, -smallest};
        const double component = std::sqrt(0.5);

        if (unify::magnitude(v) != smallest || unify::distance(v, Point{}) != smallest)
            throw runtime_error("Expected the length to round to the smallest positive double");

        if (!unify::equal(unify::normalize(v), Point{0, component, -component}, 1e-15))
            throw runtime_error("Lost the direction of a subnormal vector");

        if (!unify::zero(unify::normalize(Point{}), 0.0))
            throw runtime_error("The zero vector must remain zero");
    });

    test("Polygon normal with a finite area but an overflowing squared area", []
    {
        constexpr double side = 1e100;
        const Polygon square{{0, 0, 0}, {side, 0, 0}, {side, side, 0}, {0, side, 0}};

        if (!unify::equal(unify::normalPolygon(square), Point{0, 0, -1}, 1e-15))
            throw runtime_error("Lost the normal of a large square");
    });

    test("Centroid tolerance is independent of normal length", []
    {
        constexpr double e = unify::epsilon;
        const Polygon face{{0, 0, 1}, {4 * e, 0, 1}, {0, 2 * e, 1}};
        const Polygon thin{{0, 0, 1}, {4 * e, 0, 1}, {0, e / 8, 1}};
        const Point expected{4 * e / 3, 2 * e / 3, 1};

        for (const double z : {1.0, -1e-200, 1e200})
        {
            const Point normal{0, 0, z};

            if (!unify::equal(unify::centroidPolygon(face, normal), expected, e * 0.01))
                throw runtime_error("Scaling the normal erased a valid centroid");

            if (!unify::zero(unify::centroidPolygon(thin, normal), 0.0))
                throw runtime_error("Scaling the normal changed the area threshold");
        }
    });

    test("Distance to a long segment is independent of the starting endpoint", []
    {
        const Point a{-1e16, -1e16, 0}, b{};
        const Point on{-1, -1, 0}, off{-1, -1, 2 * unify::epsilon};

        if (!unify::pointOnLine(on, a, b) || !unify::pointOnLine(on, b, a))
            throw runtime_error("Lost a point just before the end of a long segment");

        if (unify::pointOnLine(off, a, b) || unify::pointOnLine(off, b, a))
            throw runtime_error("Accepted a point too far from a long segment");
    });

    test("Perpendicular distance at a diagonal sector boundary", []
    {
        const Point p{}, u{1, 1, 0}, v{-1, 1, 0}, normal{0, 0, 1};
        constexpr double e = unify::epsilon;

        // These points are both inside the coordinate box. Only the first is within epsilon of the ray.
        if (!unify::pointInSector(p, u, v, {0.5 * e, -0.5 * e, 0}, normal) ||
            unify::pointInSector(p, u, v, {0.9 * e, -0.9 * e, 0}, normal))
        {
            throw runtime_error("The vertex shortcut changed the perpendicular distance limit");
        }
    });

    test("A nonzero unit normal is independent of the model tolerance", []
    {
        Polygon exterior{{0, 0, 0}, {100, 0, -100}, {100, 100, -200}, {0, 100, -100}};
        vector<Polygon> holes{{{30, 30, -60}, {30, 50, -80}, {50, 50, -100}, {50, 30, -80}}};
        const auto result = unify::unifyContours(exterior, holes, Point{1, 1, 1});

        if (result.first.size() != 10)
            throw runtime_error("Expected a bridge between two tilted squares");
    });

    test("Small inclined face far from the origin", []
    {
        constexpr double a = 1'000'000.0;
        constexpr double step = 0.0001;
        constexpr double b = a + step;
        constexpr double c = a + 2 * step;
        constexpr double d = a + 0.5 * step;

        Polygon face{{a, a, a}, {b, b, a}, {c, c, b}, {d, d, b}};

        // The YZ projection is a trapezoid. Use the actual widths after rounding at this offset.
        const double width = b - a;
        const double twiceArea = (width + (c - d)) * width;

        for (int winding = 0; winding < 2; ++winding)
        {
            const double sign = winding == 0 ? 1.0 : -1.0;
            const double area = sign * twiceArea;
            const double component = sign * std::sqrt(0.5);

            for (size_t i = 0; i < face.size(); ++i)
            {
                if (!unify::equal(unify::polygonAreaVector(face), Point{-area, area, 0}, twiceArea * 1e-12))
                    throw runtime_error("Incorrect area vector at start vertex " + to_string(i));

                if (!unify::equal(unify::normalPolygon(face), Point{-component, component, 0}, 1e-12))
                    throw runtime_error("Incorrect normal at start vertex " + to_string(i));

                std::rotate(face.begin(), face.begin() + 1, face.end());
            }

            std::reverse(face.begin(), face.end());
        }
    });

    test("A midpoint on a long edge preserves the area of a thin triangle", []
    {
        // At the larger scale even individual Newell products exceed the range of double.
        for (const double step : {1024.0, std::ldexp(1.0, 490)})
        {
            const double x = 100'000'000.0 * step;
            const Point b{x, x + step, 0}, c{x + step, x + 2 * step, 0};
            const Point midpoint{b.x / 2, b.y / 2, 0};

            checkPolygonArea({Point{}, midpoint, b, c}, {0, 0, step * step});
        }
    });

    test("Subdividing a thin polygon far from the origin preserves its area", []
    {
        constexpr double origin = 0x1p58;
        constexpr double x = 100'000'000.0 * 1024.0;
        const Point a{origin, -origin, 0}, b{origin + x, -origin + x + 1024, 0};
        const Point c{b.x + 1024, b.y + 1024, 0};
        const Point p{(a.x + b.x) / 2, (a.y + b.y) / 2, 0};
        const Point q{(a.x + c.x) / 2, (a.y + c.y) / 2, 0};

        checkPolygonArea({a, p, b, c, q}, {0, 0, 1024.0 * 1024.0});
    });

    test("A small projected area survives beside two large components", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 100'000'000.0 * step;
        const Point b{x, x + step, 0}, c{x + step, x + 2 * step, x};
        const Point midpoint{b.x / 2, b.y / 2, 0};

        checkPolygonArea({Point{}, midpoint, b, c}, {-x * (x + step), x * x, step * step});
    });

    test("A thin parallelogram keeps its winding in a tilted plane", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 268'435'456.0 * step;
        constexpr double area = 2 * step * step;

        // In z = x + y the XY determinant is -step squared, independent of x.
        const Point u{x, x + step, 2 * x + step}, v{step, step, 2 * step};
        const Point corner{x + step, x + 2 * step, 2 * x + 3 * step};

        checkPolygonArea({Point{}, u, corner, v}, {-area, -area, area});
    });

    test("A concave polygon keeps its normal at every start vertex", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 100'000'000.0 * step;
        const Point b{4 * x, 4 * (x + step), 0}, c{x + step, x + 2 * step, 0}, d{4 * step, 4 * step, 0};

        checkPolygonArea({Point{}, b, c, d}, {0, 0, 8 * step * step});
    });

    test("A finite polygon area survives an overflowing coordinate difference", []
    {
        const double x = std::ldexp(1.0, 1023);
        const double y = std::ldexp(1.0, -1023);

        checkPolygonArea({{x, 0, 0}, {0, y, 0}, {-x, 0, 0}, {0, -y, 0}}, {0, 0, -4});
    });

    test("Thin triangle with nearly equal products", []
    {
        constexpr double step = 1024.0;
        constexpr double x = 100'000'000.0 * step;
        const Polygon triangle{{0, 0, 0}, {x, x + step, 0}, {x + step, x + 2 * step, 0}};

        checkTriangleArea(triangle, {0, 0, -step * step});
    });

    test("Cancellation in all three components of the triangle area", []
    {
        constexpr double n = 134'217'728.0;
        checkTriangleArea({{0, 0, 0}, {n, n + 1, n + 2}, {n + 1, n + 2, n + 3}}, {-1, 2, -1});
    });

    test("Triangle area lost when subtracting the first vertex", []
    {
        constexpr double x = 1e16;
        checkTriangleArea({{1, 0, 0}, {x, x, 0}, {2, 1, 0}}, {0, 0, -1});
    });

    test("Collinear triangles keep the default normal in both windings", []
    {
        checkTriangleArea({{0, 0, 0}, {1'000'000, 3'000'000, 0}, {0.03, 0.09, 0}}, {});

        constexpr double t = 128.00000000000045;
        checkTriangleArea({{0, 0, 0}, {t, t, 3 * t}, {2048, 2048, 6144}}, {});
    });

    test("Triangle area when its squared magnitude is out of range", []
    {
        for (const int exponent : {-400, 400})
        {
            const double side = std::ldexp(1.0, exponent);
            const auto area = unify::triangleAreaVector(Point{}, Point{side, 0, 0}, Point{0, side, 0});

            if (!unify::equal(area, Point{0, 0, side * side}, 0.0))
                throw runtime_error("Incorrect scaled cross product");
        }
    });

    test("Thin triangle with very different coordinate scales", []
    {
        const double x = std::ldexp(1.0, 700);
        const double y = std::ldexp(1.0, -700);
        checkTriangleArea({{0, 0, 0}, {x, 0, 0}, {x / 2, y, 0}}, {0, 0, 1});
    });

    test("Collinear points far from the origin", []
    {
        constexpr double a = 1'000'000.0;
        const Polygon line{{a, a, 0}, {a + 1, a + 1, 0}, {a + 0.125, a + 0.125, 0},
                           {a + 0.00001, a + 0.00001, 0}};

        if (!unify::equal(unify::normalPolygon(line), Point{0, 0, 1}))
            throw runtime_error("Expected the default normal for collinear points");
    });

    test("Custom single precision coordinates", []
    {
        struct Position32
        {
            float x, y, z;
        };

        const Position32 p{4096, 1, 0};

        if (unify::distance2(p, Position32{}) != 16777217.0 || !unify::equal(p, unify::divide(p, 1.0)))
            throw runtime_error("Incorrect result for custom coordinates");
    });

    test("Length and distance preserve coordinate precision", []
    {
        static_assert(std::is_same_v<decltype(unify::magnitude(Point{})), double>);
        static_assert(std::is_same_v<decltype(unify::magnitude2(Point{})), double>);
        static_assert(std::is_same_v<decltype(unify::distance(Point{}, Point{})), double>);
        static_assert(std::is_same_v<decltype(unify::distance2(Point{}, Point{})), double>);

        const Vector p{4096, 1, 0}, origin{};

        // The squared length is the first positive integer that float cannot represent exactly.
        constexpr double squared = 16777217;

        if (unify::magnitude2(p) != squared || unify::distance2(p, origin) != squared)
            throw runtime_error("Squared length or distance rounded to float");

        if (unify::magnitude(p) != std::sqrt(squared) || unify::distance(p, origin) != std::sqrt(squared))
            throw runtime_error("Length or distance rounded to float");
    });

    test("Closest vertex with nearly equal squared distances", []
    {
        const Vector normal{0, 0, 1};

        const vector<Vector> left{{0, 0, 0}, {-1, 0, 0}, {-1, -1, 0}, {0, -1, 0}};
        const vector<Vector> right{{4096, 1, 0}, {4096, 0, 0}, {4097, 0, 0}, {4097, 1, 0}};

        if (unify::getClosestVertex(right, left.front(), normal) != 1)
            throw runtime_error("Expected the vertex at distance 4096");

        const auto [i, j] = unify::getClosestVertex(right, left, normal);

        if (i != 1 || j != 0)
            throw runtime_error("Expected the shortest connection between the rectangles");
    });

    test("Closest vertex with float coordinates", []
    {
        struct Position32
        {
            float x, y, z;
        };

        const Position32 normal{0, 0, 1};
        const vector<Position32> left{{0, 0, 0}, {-1, 0, 0}, {-1, -1, 0}, {0, -1, 0}};
        const vector<Position32> right{{4096, 1.75f, 0}, {4096, 1.875f, 0}, {4097, 1.875f, 0}, {4097, 1.75f, 0}};

        // In float, the first squared distance rounds up past the second one.
        const auto nearest = unify::getClosestVertex(right, left.front(), normal);
        const auto [i, j] = unify::getClosestVertex(right, left, normal);

        if (nearest != 0 || i != 0 || j != 0)
            throw runtime_error("Rounding the best distance changed the closest vertex");
    });

    test("Empty polygons have no closest vertex pair", []
    {
        const Point normal{0, 0, 1};
        const Polygon empty;
        const Polygon triangle{{0, 0, 0}, {0, 1, 0}, {1, 0, 0}};
        const auto missing = std::pair(unify::invalidIndex, unify::invalidIndex);

        if (unify::getClosestVertex(empty, triangle, normal) != missing ||
            unify::getClosestVertex(triangle, empty, normal) != missing ||
            unify::getClosestVertex(empty, empty, normal) != missing)
        {
            throw runtime_error("Expected two invalid indices for empty input");
        }
    });

    test("Shortest bridge when both squared lengths round to the same float", []
    {
        const vector<Vector> plate{{0, 0, 0}, {8193, 0, 0}, {8193, 20000, 0}, {0, 20000, 0}};

        constexpr double right = 4097.0 + 1.0 / 16384;
        const vector<Vector> opening{{4096, 1, 0}, {4096, 3, 0}, {right, 3, 0}, {right, 1, 0}};

        const auto polygon = unify::unify(plate, {opening});

        if (polygon.size() != 10 || !unify::equal(polygon[1], plate[1]) || !unify::equal(polygon[2], opening[3]))
            throw runtime_error("Expected the shorter bridge from the bottom right corner");
    });

    test("Polygon area beyond the float range", []
    {
        constexpr double side = 1e20;
        const vector<Vector> square{{0, 0, 0}, {side, 0, 0}, {side, side, 0}, {0, side, 0}};
        const auto area = unify::polygonAreaVector(square);

        if (area.z != -2 * side * side || !unify::equal(unify::normalPolygon(square), Vector{0, 0, -1}))
            throw runtime_error("Expected a finite area vector and negative Z normal");
    });

    test("Area and fallback normal without a default constructor", []
    {
        struct Position
        {
            Position(double x, double y, double z) : x(x), y(y), z(z)
            {
            }

            double x, y, z;
        };

        vector<Position> polygon{{0, 0, 0}, {0, 1, 0}};

        if (!unify::zero(unify::polygonAreaVector(polygon), 0.0))
            throw runtime_error("Expected zero area for two points");

        polygon.emplace_back(0, 1, 1);

        if (!unify::equal(unify::fastApproxNormalPolygon(polygon), Position{-1, 0, 0}))
            throw runtime_error("Expected the fallback normal along negative X");
    });

    test("Normalize zero and short vectors", []
    {
        const auto zero = unify::normalize(Point{});

        if (zero.x != 0 || zero.y != 0 || zero.z != 0)
            throw runtime_error("Expected the zero vector to remain unchanged");

        const auto direction = unify::normalize(Point{-0.5 * unify::epsilon, 0, 0});

        if (direction.x != -1 || direction.y != 0 || direction.z != 0)
            throw runtime_error("Expected a unit vector below the distance tolerance");
    });

    test("Normalize preserves double precision", []
    {
        const auto direction = unify::normalize(unify::Vector{0, 3, 4});

        if (direction.x != 0 || !std::isfinite(direction.y) || !std::isfinite(direction.z) ||
            std::abs(direction.y - 0.6) > 1e-15 || std::abs(direction.z - 0.8) > 1e-15)
        {
            throw runtime_error("Expected a double precision unit vector");
        }
    });

    test("Orthogonal on and near the Z axis", []
    {
        constexpr double e = unify::epsilon;

        for (const double z : {1.0, -1.0})
        {
            if (!unify::equal(unify::orthogonal(Point{0, 0, z}), Point{1, 0, 0}))
                throw runtime_error("Expected the X axis for a normal along Z");

            for (const Point normal : {Point{e / 2, 0, z}, Point{-e / 2, e, z}})
            {
                const auto u = unify::orthogonal(normal);

                if (unify::dot(u, u) == 0.0 || unify::dot(u, normal) != 0.0)
                    throw runtime_error("Expected a nonzero vector perpendicular to the normal");
            }
        }
    });

    test("Small YZ square with both windings", []
    {
        constexpr double side = 0.0005;
        Polygon square = {{0, 0, 0}, {0, side, 0}, {0, side, side}, {0, 0, side}};

        if (!unify::equal(unify::normalPolygon(square), Point{-1, 0, 0}))
            throw runtime_error("Expected the normal to point along negative X");

        std::reverse(square.begin(), square.end());

        if (!unify::equal(unify::normalPolygon(square), Point{1, 0, 0}))
            throw runtime_error("Expected the reversed normal to point along positive X");
    });

    test("Tilted triangle near the area tolerance", []
    {
        // Each nonzero area component is 0.8 * epsilon2, but the vector length exceeds epsilon2.
        constexpr double base = 2.0 * unify::epsilon;
        constexpr double height = 0.4 * unify::epsilon;
        const Polygon triangle = {{0, 0, 0}, {base, 0, 0}, {2 * base, height, height}};

        const auto component = std::sqrt(0.5);

        if (!unify::equal(unify::normalPolygon(triangle), Point{0, component, -component}, 1e-6))
            throw runtime_error("Expected the normal of the tilted triangle");
    });

    test("Fallback normal for thin polygons with both windings", []
    {
        // Scale both axes with epsilon to keep the narrow gaps proportional.
        constexpr double e = unify::epsilon;
        constexpr double ratio = 1'000'000.0;
        constexpr double span = ratio * e;
        constexpr double gap = e / ratio;

        const Polygon narrow = {{0, 0, 0}, {0, 2 * span, 0}, {0, 8 * span, 0.5 * e},
                                {0, 2 * span - 2 * e, -0.23 * gap}};
        const Polygon arrow = {{0, 0, 0}, {0, 4 * e, 0}, {0, 2 * e, 0.5 * e}, {0, 5.25 * e, -0.125 * e}};
        const Polygon bent = {{0, 0, 0}, {0, span, 0}, {0, 2 * span, 0.5 * e}, {0, 3 * span, -0.5 * e},
                              {0, 2 * span, 0.5 * e - 0.125 * gap}, {0, span, -0.125 * gap}};

        // Without the area vector the first triangle determines the direction.

        if (!unify::equal(unify::fastApproxNormalPolygon(narrow), Point{-1, 0, 0}))
            throw runtime_error("Expected the normal of the first triangle");

        // A local triangle can have the opposite winding to the entire polygon.

        for (auto polygon : {narrow, arrow, bent})
        {
            for (const double sign : {1.0, -1.0})
            {
                for (size_t i = 0; i < polygon.size(); ++i)
                {
                    if (!unify::equal(unify::normalPolygon(polygon), Point{sign, 0, 0}))
                        throw runtime_error("Incorrect fallback normal at start vertex " + to_string(i));

                    std::rotate(polygon.begin(), polygon.begin() + 1, polygon.end());
                }

                std::reverse(polygon.begin(), polygon.end());
            }
        }
    });

    test("Collinear points keep the default normal", []
    {
        // Newell's sum can leave a small negative Z component for this ordering.
        const Polygon line = {{0.00001, 0.00001, 0}, {0.125, 0.125, 0}, {1, 1, 0}, {0, 0, 0}};

        if (!unify::equal(unify::normalPolygon(line), Point{0, 0, 1}))
            throw runtime_error("Expected positive Z for collinear points");
    });

    test("Turn tolerance on short and long edges", []
    {
        const Point a{0, 0, 0};
        const Point normal{0, 0, 1};

        for (const double length : {0.001, 1.0, 1000.0})
        {
            const Point b{length, 0, 0};

            const auto u = unify::subtract(b, a);
            const auto reverse = unify::subtract(a, b);

            const Point inside{length * 0.5, 0.5 * unify::epsilon, 0};
            const Point outside{length * 0.5, 2.0 * unify::epsilon, 0};

            if (unify::turn(a, u, normal, inside) != TurnDirection::NoTurn ||
                unify::turn(b, reverse, normal, inside) != TurnDirection::NoTurn)
            {
                throw runtime_error("Expected NoTurn within tolerance on edge of length " + to_string(length));
            }

            if (unify::turn(a, u, normal, outside) != TurnDirection::Left ||
                unify::turn(b, reverse, normal, outside) != TurnDirection::Right)
            {
                throw runtime_error("Incorrect turn outside tolerance on edge of length " + to_string(length));
            }

            if (unify::turn(a, u, normal, inside, 0.0) != TurnDirection::Left ||
                unify::turn(b, reverse, normal, inside, 0.0) != TurnDirection::Right ||
                unify::turn(a, u, normal, b, 0.0) != TurnDirection::NoTurn)
            {
                throw runtime_error("Incorrect turn with zero tolerance on edge of length " + to_string(length));
            }

            if (unify::turn(a, u, normal, inside, 0.25 * unify::epsilon) != TurnDirection::Left ||
                unify::turn(a, u, normal, outside, 4.0 * unify::epsilon) != TurnDirection::NoTurn)
            {
                throw runtime_error("Incorrect custom turn tolerance on edge of length " + to_string(length));
            }
        }

        // Squaring this offset would round it to zero.
        const Vector offset{0, 1e-200, 0};

        if (unify::turn(Vector{}, Vector{1, 0, 0}, Vector{0, 0, 1}, offset, 0.0) != TurnDirection::Left)
            throw runtime_error("Zero tolerance lost the sign of a small double precision offset");
    });

    test("Convex and reflex sectors with short and long edges", []
    {
        const Point p{0, 0, 0};
        const Point normal{0, 0, 1};

        constexpr double within = 0.5 * unify::epsilon;
        constexpr double beyond = 2.0 * unify::epsilon;

        for (const double length : {0.001, 1000.0})
        {
            const Point u{length, 0, 0};
            const Point v{0, length, 0};

            if (!unify::pointInSector(p, u, v, p, normal) || !unify::pointInSector(p, u, v, u, normal) ||
                !unify::pointInSector(p, u, v, v, normal))
            {
                throw runtime_error("Sector excluded its vertex or boundary");
            }

            if (!unify::pointInSector(p, u, v, {1, -within, 0}, normal) ||
                unify::pointInSector(p, u, v, {-beyond, 1, 0}, normal))
            {
                throw runtime_error("Incorrect 90 degree sector for edge length " + to_string(length));
            }

            if (!unify::pointInSector(p, v, u, {within, 1, 0}, normal) ||
                unify::pointInSector(p, v, u, {1, beyond, 0}, normal))
            {
                throw runtime_error("Incorrect 270 degree sector for edge length " + to_string(length));
            }
        }
    });

    test("Nearly coincident sector boundaries in a tilted plane", []
    {
        // Each nonzero cross component is the difference of two products that round to the same double.
        constexpr double n = 134'217'728.0;
        const Point p{5, 1, 5}, q{5, 11, 5};
        const Point u{n, n + 1, n}, v{n + 1, n + 2, n + 1};
        const auto normal = unify::normalize(Point{-1, 0, 1});
        const auto reversed = unify::multiply(normal, -1.0);

        if (!unify::pointInSector(p, u, v, q, normal) || unify::pointInSector(p, v, u, q, normal))
            throw runtime_error("Lost the reflex sector when the cross product rounded to zero");

        if (unify::pointInSector(p, u, v, q, reversed) || !unify::pointInSector(p, v, u, q, reversed))
            throw runtime_error("Reversing the normal did not reverse the sector");
    });

    test("A narrow sector still uses distance tolerance at its boundaries", []
    {
        constexpr double eps = unify::epsilon;
        const Point p{}, normal{0, 0, 1};
        const Point u{1, 0, 0}, v{1, -0.25 * eps, 0};
        const Point middle{16, -2 * eps, 0}, nearEdge{16, -0.5 * eps, 0};

        if (!unify::pointInSector(p, u, v, {0, 1, 0}, normal))
            throw runtime_error("Distance tolerance erased the reflex sector");

        if (unify::pointInSector(p, u, v, middle, normal) || !unify::pointInSector(p, v, u, middle, normal))
            throw runtime_error("Misclassified a point between the two rays");

        if (!unify::pointInSector(p, u, v, nearEdge, normal) ||
            !unify::pointInSector(p, v, u, nearEdge, normal))
        {
            throw runtime_error("Excluded a point within tolerance of the common boundary");
        }
    });

    test("Sector direction across extreme scales", []
    {
        const Point p{}, q{0, 1, 0}, normal{0, 0, 1};

        for (const double scale : {1e-200, 1e200})
        {
            const Point u{scale, scale, 0}, v{scale, 0.5 * scale, 0};

            if (!unify::pointInSector(p, u, v, q, normal) || unify::pointInSector(p, v, u, q, normal))
                throw runtime_error("Scaling the boundary vectors changed the sector");
        }
    });

    test("Distance to a short segment", []
    {
        const Point a{0, 0, 0};
        const Point b{0.001, 0, 0};

        constexpr double inside = 0.5 * unify::epsilon;
        constexpr double outside = 2.0 * unify::epsilon;

        if (!unify::pointOnLine({0.0005, 0, inside}, a, b) || unify::pointOnLine({0.0005, 0, outside}, a, b))
            throw runtime_error("Incorrect distance to the segment");

        if (!unify::pointOnLine({-inside, 0, 0}, a, b) || unify::pointOnLine({-outside, 0, 0}, a, b) ||
            !unify::pointOnLine({b.x + inside, 0, 0}, a, b) || unify::pointOnLine({b.x + outside, 0, 0}, a, b))
        {
            throw runtime_error("Incorrect distance past an endpoint");
        }

        if (!unify::pointOnLine({0, inside, 0}, a, a) || unify::pointOnLine({0, outside, 0}, a, a))
            throw runtime_error("Incorrect distance to a zero-length segment");

        const Point normal{0, 0, 1};

        if (!unify::lineIntersectLine(a, b, {-inside, -1, 0}, {-inside, 1, 0}, normal) ||
            unify::lineIntersectLine(a, b, {-outside, -1, 0}, {-outside, 1, 0}, normal))
        {
            throw runtime_error("Incorrect tolerance for a crossing past an endpoint");
        }
    });

    test("Crossing near the end of a long segment", []
    {
        const Point a{-1000, 0, 0};
        const Point b{0.001, 0, 0};
        const Point p{0.00099, 0, 0};
        const Point c{p.x, -1, 0};
        const Point d{p.x, 1, 0};
        const Point normal{0, 0, 1};

        if (!unify::pointOnLine(p, a, b) || !unify::pointOnLine(p, b, a))
            throw runtime_error("Missed a point just inside the segment");

        if (!unify::lineIntersectLine(a, b, c, d, normal) || !unify::lineIntersectLine(b, a, c, d, normal))
            throw runtime_error("Missed a crossing just inside the segment");

        if (unify::lineIntersectLine(a, b, {0.0011, -1, 0}, {0.0011, 1, 0}, normal))
            throw runtime_error("Accepted a crossing outside the segment");
    });

    test("Turn at the distance limit", []
    {
        const Point normal{0, 0, 1};
        constexpr double limit = 1e-6;

        const Point inside{0.5, std::nextafter(limit, 0.0), 0};
        const Point boundary{0.5, limit, 0};
        const Point outside{0.5, std::nextafter(limit, 1.0), 0};

        for (const double length : {1.0, 3.0, 1000.0})
        {
            const Point u{length, 0, 0};

            if (unify::turn(Point{}, u, normal, inside, limit) != TurnDirection::NoTurn ||
                unify::turn(Point{}, u, normal, boundary, limit) != TurnDirection::NoTurn ||
                unify::turn(Point{}, u, normal, outside, limit) != TurnDirection::Left)
            {
                throw runtime_error("The distance limit must include its boundary");
            }
        }
    });

    test("Unit determinant in a tilted plane", []
    {
        // The two products in each nonzero cross component differ by one at a scale of 1e16.
        const Point a{};
        const Point b{100000000, 100000001, 100000000};
        const Point q{100000001, 100000002, 100000001};

        const auto normal = unify::normalize(Point{-1, 0, 1});

        if (unify::turn(a, b, normal, q, 0.0) != TurnDirection::Right ||
            unify::turnOnLine(b, a, normal, q, 0.0) != TurnDirection::Left ||
            unify::turnOnLine(a, b, normal, b, 0.0) != TurnDirection::NoTurn)
        {
            throw runtime_error("Lost the orientation of a nearly collinear triple");
        }
    });

    test("Turn recovers coordinate differences", []
    {
        // Subtracting one from 1e16 rounds back to 1e16 in double.
        const Point a{1, 0, 0}, b{1e16, 1e16, 0}, q{2, 1, 0};
        const Point normal{0, 0, 1};

        if (unify::turnOnLine(a, b, normal, q, 0.0) != TurnDirection::Right ||
            unify::turnOnLine(b, a, normal, q, 0.0) != TurnDirection::Left ||
            unify::turn(a, Point{1, 1, 0}, normal, b, 0.0) != TurnDirection::Left)
        {
            throw runtime_error("Rounding a coordinate difference erased a turn");
        }
    });

    test("Four turns at a shallow crossing", []
    {
        // The closest endpoint is about 1.399e-6 from the opposite line.
        const Point a{-11855784175.669178, -27424430214.402565, 0};
        const Point b{4921431824.330823, -2995266779.870114, 0};
        const Point c{14922487105.96276, 11567185893.611725, 0};
        const Point d{-1854728894.0372372, -12861977540.920889, 0};

        checkIntersection(a, b, c, d, {0, 0, 1}, true);

        for (const double z : {-1.0, 1.0})
        {
            const Point normal{0, 0, z};

            const auto left = z > 0.0 ? TurnDirection::Left : TurnDirection::Right;
            const auto right = z > 0.0 ? TurnDirection::Right : TurnDirection::Left;

            for (const double tolerance : {0.0, 1e-6})
            {
                if (unify::turnOnLine(a, b, normal, c, tolerance) != left ||
                    unify::turnOnLine(a, b, normal, d, tolerance) != right ||
                    unify::turnOnLine(c, d, normal, a, tolerance) != right ||
                    unify::turnOnLine(c, d, normal, b, tolerance) != left ||
                    unify::turnOnLine(d, c, normal, b, tolerance) != right)
                {
                    throw runtime_error("Reversing a segment or normal changed the crossing");
                }
            }
        }
    });

    test("Turn across extreme scales", []
    {
        const Point normal{0, 0, 1};

        for (const double scale : {1e-200, 1e200})
        {
            const Point u{scale, 0, 0};
            const Point q{0, scale, 0};

            if (unify::turn(Point{}, u, normal, q, 0.0) != TurnDirection::Left ||
                unify::turn(Point{}, u, normal, q, scale) != TurnDirection::NoTurn ||
                unify::turn(Point{}, u, normal, q, 0.5 * scale) != TurnDirection::Left)
            {
                throw runtime_error("Scaling the geometry changed the turn");
            }
        }
    });

    test("Crossing between almost parallel segments", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};

        for (const double height : {10.0 * unify::epsilon, 0.25 * unify::epsilon})
        {
            const Point c{0, -height, 0}, d{100, height, 0};

            checkIntersection(a, b, c, d, normal, true);
            checkIntersection(a, b, {0, height, 0}, {100, 2 * height, 0}, normal, false);
        }
    });

    test("Shallow crossing in a tilted plane far from the origin", []
    {
        constexpr double x = 1'000'000.0;
        constexpr double h = 10.0 * unify::epsilon;
        const Point a{x, x, x}, b{x + 100, x, x + 100};
        const Point c{x, x - h, x}, d{x + 100, x + h, x + 100};
        const auto normal = unify::normalize(Point{-1, 0, 1});

        checkIntersection(a, b, c, d, normal, true);

        if (!unify::lineIntersectPolygon(Polygon{c, d}, a, b, normal, false, false, true))
            throw runtime_error("Missed a crossing on an open contour");
    });

    test("Shallow crossing in a large plane with a rounded unit normal", []
    {
        // All four points lie on z = 2x - y. Rounding the unit normal can move a point by more than epsilon.
        constexpr double x = 100'000'000'000.0;
        const Point a{}, b{x, x / 2, 1.5 * x};
        const Point c{x / 5, x / 10 + 1, 0.3 * x - 1};
        const Point d{0.8 * x, 0.4 * x - 1, 1.2 * x + 1};

        checkIntersection(a, b, c, d, unify::normalize(Point{-2, 1, 1}), true);
    });

    test("Endpoint contact and collinear segments", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};

        checkIntersection(a, b, a, {100, 1e-5, 0}, normal, true);
        checkIntersection(a, b, {50, 0, 0}, {100, 1e-5, 0}, normal, true);
        checkIntersection(a, b, {25, 0, 0}, {75, 0, 0}, normal, false);
        checkIntersection(a, b, {0, 1e-7, 0}, {100, 1e-7, 0}, normal, false);
        checkIntersection(a, b, a, a, normal, false);
        checkIntersection(a, b, {50, -1e-7, 0}, {50, 1e-7, 0}, normal, false);
    });

    test("Distance past a segment endpoint", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};
        constexpr double inside = 0.5 * unify::epsilon;
        constexpr double outside = 1.5 * unify::epsilon;

        checkIntersection(a, b, {-inside, -1, 0}, {-inside, 1, 0}, normal, true);
        checkIntersection(a, b, {-outside, -1, 0}, {-outside, 1, 0}, normal, false);
    });

    test("A projected crossing must respect the distance in 3D", []
    {
        const Point a{}, b{100, 0, 0};
        const Point normal{0, 0, 1};
        constexpr double inside = 0.5 * unify::epsilon;
        constexpr double outside = 1.5 * unify::epsilon;

        checkIntersection(a, b, {50, -1, inside}, {50, 1, inside}, normal, true);
        checkIntersection(a, b, {50, -1, outside}, {50, 1, outside}, normal, false);
        checkIntersection(a, b, {0, -1e-5, outside}, {100, 1e-5, outside}, normal, false);

        // At the midpoint the gap is half the height of the last endpoint.
        checkIntersection(a, b, {0, -1e-5, 0}, {100, 1e-5, 2 * unify::epsilon}, normal, true);
        checkIntersection(a, b, {0, -1e-5, 0}, {100, 1e-5, 3 * unify::epsilon}, normal, false);
    });

    test("Short and nearly parallel segments", []
    {
        const Point a{0, 0, 0};
        const Point normal{0, 0, 1};

        if (!unify::lineIntersectLine(a, {0.001, 0, 0}, {0.0005, -0.001, 0}, {0.0005, 0.001, 0}, normal))
            throw runtime_error("Short perpendicular segments treated as parallel");

        const Point b{1000000, 0, 0};
        const Point c{0, -2.0 * unify::epsilon * b.x, 0};

        if (!unify::lineIntersectLine(a, b, c, {b.x, 10.0 * unify::epsilon, 0}, normal))
            throw runtime_error("Missed a shallow crossing");

        double t1 = 0.0, t2 = 0.0;

        if (unify::intersect(a, b, c, b, t1, t2))
            throw runtime_error("Parallel lines have no unique closest pair");

        // The intersection of the infinite lines lies beyond both segments.
        const Point shallow{b.x, 0.5 * unify::epsilon * b.x, 0};

        if (!unify::intersect(a, b, c, shallow, t1, t2) ||
            !unify::equal(t1, 4.0, 1e-12) || !unify::equal(t2, 4.0, 1e-12))
        {
            throw runtime_error("Lost the crossing of two nonparallel lines");
        }
    });

    test("Closest points across the polygon plane", []
    {
        const Point a{0, 0, 0}, b{100, 0, 0};
        const Point normal{0, 0, 1};
        constexpr double inside = 0.5 * unify::epsilon;
        constexpr double outside = 1.5 * unify::epsilon;

        checkIntersection(a, b, {50, 0, -1}, {50, 0, 1}, normal, true);
        checkIntersection(a, b, {50, inside, -1}, {50, inside, 1}, normal, true);
        checkIntersection(a, b, {50, outside, -1}, {50, outside, 1}, normal, false);
    });

    test("Rounded directions must not create a crossing", []
    {
        for (const double k : {0x1p-19, 0x1p-23})
        {
            const double x = std::ldexp(k, 54), y = 0.75 * x;
            const Point a{-k, k, 0}, b{x, y, 0};
            const Point c{0, 3 * k, 0}, d{x - 2 * k, y, 0};

            checkIntersection(a, b, c, d, {0, 0, 1}, false);
            checkIntersection(a, b, {0, 0, 0}, d, {0, 0, 1}, true);
        }
    });

    test("Closest points at extreme scales", []
    {
        double t1 = 0.0, t2 = 0.0;

        for (const double scale : {1e-200, 1e200})
        {
            const unify::Vector u{scale, 0, 0}, v{0, scale, 0};
            const unify::Vector offset{0.5 * scale, -0.5 * scale, 0};

            if (!unify::closestPointParameters(offset, u, v, t1, t2) || t1 != 0.5 || t2 != 0.5)
                throw runtime_error("The closest points should be at the midpoints");

            if (unify::closestPointParameters(offset, u, u, t1, t2))
                throw runtime_error("Parallel lines have no unique closest pair");
        }

        checkIntersection({}, {1e200, 0, 0}, {5e199, -5e199, 0}, {5e199, 5e199, 0}, {0, 0, 1}, true);

        if (unify::closestPointParameters({1e200, 0, 0}, {1e-200, 0, 0}, {0, 1, 0}, t1, t2))
            throw runtime_error("Accepted a parameter outside the range of double");
    });

    test("Closest points at a tiny nonzero angle", []
    {
        const Point a{}, u{1, 0, 0};
        const Point b{0, -1e-200, 0}, v{1, 2e-200, 0};
        double t1 = 0.0, t2 = 0.0;

        if (!unify::intersect(a, u, b, v, t1, t2) || t1 != 0.5 || t2 != 0.5)
            throw runtime_error("Squaring the cross product erased the intersection");
    });

    test("Parallelism with nearly equal products", []
    {
        constexpr double n = 134'217'728.0;
        const Point u{n, n + 1, 0}, v{n + 1, n + 2, 0};
        const Point offset{-1, -1, 0};
        double t1 = 0.0, t2 = 0.0;

        if (!unify::intersect(Point{}, u, offset, v, t1, t2) || t1 != 1.0 || t2 != 1.0)
            throw runtime_error("The directions have a nonzero determinant");
    });

    test("Small square centroid with both windings", []
    {
        constexpr double side = 0.0005;
        Polygon square = {{2, 0, 0}, {2, side, 0}, {2, side, side}, {2, 0, side}};

        const Point expected{2, side / 2, side / 2};

        const auto normal = unify::normalPolygon(square);

        if (!unify::equal(unify::centroidPolygon(square, normal), expected))
            throw runtime_error("Incorrect centroid for a small YZ square");

        std::reverse(square.begin(), square.end());

        if (!unify::equal(unify::centroidPolygon(square, normal), expected))
            throw runtime_error("Reversing the winding changed the centroid");
    });

    test("Centroid near the area tolerance", []
    {
        constexpr double e = unify::epsilon;
        const Polygon triangle = {{0, 0, 1}, {4 * e, 0, 1}, {0, e, 1}};

        const Point expected{4 * e / 3, e / 3, 1};

        for (const double z : {1.0, -0.01, 10.0})
        {
            const Point normal{0, 0, z};

            if (!unify::equal(unify::centroidPolygon(triangle, normal), expected, 0.01 * e))
                throw runtime_error("Scaling the normal changed the centroid");
        }

        const Polygon thin = {{0, 0, 1}, {4 * e, 0, 1}, {0, e / 8, 1}};

        if (!unify::equal(unify::centroidPolygon(thin, Point{0, 0, 10}), Point{}))
            throw runtime_error("Expected a zero centroid below the area tolerance");
    });

    test("Concave centroid at large coordinates", []
    {
        // Scaling the L by 14 puts its centroid exactly at (19, 19, 0) before translation.
        Polygon shape = {{0, 56, 0}, {14, 56, 0}, {14, 14, 0}, {56, 14, 0}, {56, 0, 0}, {0, 0, 0}};

        const Point offset{1000000, 1000000, 0};

        for (auto& p : shape)
            p = unify::add(p, offset);

        const Point expected{1000019, 1000019, 0};

        const auto normal = unify::normalPolygon(shape);

        for (size_t i = 0; i < shape.size(); ++i)
        {
            if (!unify::equal(unify::centroidPolygon(shape, normal), expected))
                throw runtime_error("Incorrect centroid at start vertex " + to_string(i));

            std::rotate(shape.begin(), shape.begin() + 1, shape.end());
        }
    });

    test("Concave centroid", []
    {
        const Polygon shape = {{0, 4, 0}, {1, 4, 0}, {1, 1, 0}, {4, 1, 0}, {4, 0, 0}, {0, 0, 0}};

        const auto normal = unify::normalPolygon(shape);
        const auto center = unify::centroidPolygon(shape, normal);

        constexpr double expected = 19.0 / 14.0;

        if (!std::isfinite(center.x) || !std::isfinite(center.y) || center.z != 0 ||
            std::abs(center.x - expected) > 1e-6 || std::abs(center.y - expected) > 1e-6)
        {
            throw runtime_error("Expected centroid (19/14, 19/14, 0), got (" + to_string(center.x) + ", " +
                                to_string(center.y) + ", " + to_string(center.z) + ")");
        }
    });

    const Polygon outline = {{0, 0, 0}, {100, 0, 0}, {100, 240, 0}, {75, 14, 0}, {60, 100, 0},
                             {50, 30, 0}, {40, 100, 0}, {25, 14, 0}, {0, 240, 0}};

    Polygon uShape = {{10, 10, 0}, {10, 90, 0}, {12, 90, 0}, {12, 12, 0},
                      {88, 12, 0}, {88, 90, 0}, {90, 90, 0}, {90, 10, 0}};

    for (size_t i = 0; i < uShape.size(); ++i)
    {
        test("U-shaped hole starting at vertex " + to_string(i), [&]
        {
            checkPolygon(unify::unify(outline, {uShape}), 19, 8888);
        });
        std::rotate(uShape.begin(), uShape.begin() + 1, uShape.end());
    }

    for (const double scale : {1.0, 0.001, 0.0003, 0.0001})
    {
        test("plate.obj at scale " + to_string(scale), [scale]
        {
            const auto [outside, holes] = readPlate(scale);
            checkPolygon(unify::unify(outside, holes), 527, -plateArea * scale * scale);
        });
    }

    test("Plate with 50 holes far from the origin", []
    {
        auto [outside, holes] = readPlate(1.0);

        const auto translate = [](Polygon& contour)
        {
            for (auto& p : contour)
            {
                p.x += 1000000;
                p.y += 1000000;
            }
        };

        translate(outside);

        for (auto& hole : holes)
            translate(hole);

        const auto plate = unify::unify(outside, holes);
        const auto area = areaXY(plate);

        if (plate.size() != 527 || !std::isfinite(area) || std::abs(area + plateArea) > 1e-5)
            throw runtime_error("Translation changed the area of the plate");
    });

    test("plate.obj in XZ", []
    {
        checkRotatedPlate({1, 0, 0}, {0, 0, 1});
    });

    test("plate.obj in YZ", []
    {
        checkRotatedPlate({0, 1, 0}, {0, 0, 1});
    });

    test("plate.obj rotated about multiple axes", []
    {
        checkRotatedPlate({1.0 / 3, 2.0 / 3, 2.0 / 3}, {-2.0 / 3, -1.0 / 3, 2.0 / 3});
    });

#if __has_include(<Triangulate3DPolygon/TriangulatePolygon.h>)
    test("plate.obj triangulated", []
    {
        const auto [outside, holes] = readPlate(1.0);
        const auto polygon = unify::unify(outside, holes);

        vector<triangulate::Point> points;
        points.reserve(polygon.size());

        for (const auto& p : polygon)
            points.emplace_back(p.x, p.y, p.z);

        const auto triangles = triangulate::triangulate(points);

        if (triangles.size() != 525)
            throw runtime_error("Expected 525 triangles, got " + to_string(triangles.size()));

        double area = 0;

        for (const auto& triangle : triangles)
            area += std::abs(turnXY(triangle.p0, triangle.p1, triangle.p2)) / 2;

        if (!std::isfinite(area) || std::abs(area - plateArea) > plateArea * 1e-6)
            throw runtime_error("Unexpected triangulated area " + to_string(area));
    });
#else
    std::cout << "SKIP  plate.obj triangulated (Triangulate3DPolygon not on the include path)\n";
#endif

    test("Labyrinth seal, 48 slots and centre bore", []
    {
        checkSeal(1.0);
    });

    test("Labyrinth seal, openings of 1/32", []
    {
        checkSeal(1.0 / 32);
    });

    test("Maze, 32 walls and 330 holes", checkMaze);
    test("128-tooth gear, 241 concave holes", checkGear);

    test("Tilted tube sheet, 256 bores at large coordinates", []
    {
        auto [sheet, bores] = tubeSheet(16);
        tilt(sheet);

        for (auto& bore : bores)
            tilt(bore);

        checkContours(sheet, bores);
    });

    if (argc == 2)
    {
        std::cout << "Running the 1024-bore stress test...\n";
        std::cout.flush();

        test("Tube sheet, 1024 bores", []
        {
            const auto [sheet, bores] = tubeSheet(32);
            checkContours(sheet, bores);
        });
    }

    std::cout << total - failed << " passed, " << failed << " failed\n";
    return failed == 0 ? 0 : 1;
}
