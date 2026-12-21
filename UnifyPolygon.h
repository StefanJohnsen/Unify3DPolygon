#pragma once
/*
  UnifyPolygon.h

  C++17 header for joining the contours of a planar 3D polygon with holes.

  Copyright (c) 2026 FalconCoding

  Author: Stefan Falk Johnsen
  Email: stefan.johnsen@outlook.com
  GitHub: https://github.com/StefanJohnsen

  This software is released under the MIT License.

  The turn and area calculations use expansion arithmetic adapted from Jonathan Richard
  Shewchuk's public-domain predicates.c (1996), the code for his paper Adaptive Precision
  Floating-Point Arithmetic (1997). See https://www.cs.cmu.edu/~quake/robust.html
 */

#ifndef UNIFY_POLYGON
#define UNIFY_POLYGON

#include <vector>
#include <unordered_map>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <limits>
#include <iterator>
#include <utility>

#ifndef UNIFY_EPSILON
#define UNIFY_EPSILON 1e-6
#endif

namespace unify
{
    static constexpr double epsilon = UNIFY_EPSILON;
    static constexpr double epsilon2 = epsilon * epsilon;
    static constexpr double epsilon4 = epsilon2 * epsilon2;

    static constexpr size_t invalidIndex = (std::numeric_limits<size_t>::max)();

    using iteratorPosition = std::vector<uint32_t>::iterator::difference_type;

    struct Point
    {
        Point() = default;

        Point(double x, double y, double z) : x(x), y(y), z(z)
        {
        }

        // Convert to double before subtracting. A difference of two floats can need more digits than a float holds.
        template <typename T>
        explicit Point(const T& p) : x(p.x), y(p.y), z(p.z)
        {
        }

        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
    };

    // A vector is the move from one point to another. Both hold three coordinates and share one type.
    using Vector = Point;

    // Calculations use double. Return the result in the caller's point type.
    template <typename T>
    T convert(const Vector& v)
    {
        return {static_cast<decltype(T::x)>(v.x), static_cast<decltype(T::y)>(v.y), static_cast<decltype(T::z)>(v.z)};
    }

    inline bool equal(double a, double b, double tolerance)
    {
        return std::fabs(a - b) <= tolerance;
    }

    inline bool equal(double a, double b)
    {
        return unify::equal(a, b, epsilon);
    }

    inline bool zero(double d)
    {
        return unify::equal(d, 0.0);
    }

    inline bool unit(double d)
    {
        return unify::equal(d, 1.0);
    }

    inline double magnitude2(double x, double y, double z)
    {
        return x * x + y * y + z * z;
    }

    // std::hypot is slow. It is only used when the square is too large or too small for a double.
    inline double magnitude(double x, double y, double z)
    {
        const double squared = unify::magnitude2(x, y, z);

        if (std::isnormal(squared))
            return std::sqrt(squared);

        return std::hypot(x, y, z);
    }

    template <typename T = Point, typename = decltype(T::x)>
    bool equal(const T& p, const T& q, double tolerance)
    {
        if (!unify::equal(p.x, q.x, tolerance))
            return false;

        if (!unify::equal(p.y, q.y, tolerance))
            return false;

        return unify::equal(p.z, q.z, tolerance);
    }

    template <typename T = Point, typename = decltype(T::x)>
    bool equal(const T& p, const T& q)
    {
        return unify::equal(p, q, epsilon);
    }

    template <typename T = Point>
    bool zero(const T& p, double tolerance)
    {
        if (!unify::equal(p.x, 0.0, tolerance))
            return false;

        if (!unify::equal(p.y, 0.0, tolerance))
            return false;

        return unify::equal(p.z, 0.0, tolerance);
    }

    template <typename T = Point, typename = decltype(T::x)>
    bool zero(const T& p)
    {
        return unify::zero(p, epsilon);
    }

    // The operators take Point and Vector. Convert another point type with Vector(p) first.
    inline Vector operator+(const Point& a, const Point& b) noexcept
    {
        return {a.x + b.x, a.y + b.y, a.z + b.z};
    }

    inline Vector operator-(const Point& a, const Point& b) noexcept
    {
        return {a.x - b.x, a.y - b.y, a.z - b.z};
    }

    inline Vector& operator+=(Vector& a, const Point& b) noexcept
    {
        a.x += b.x;
        a.y += b.y;
        a.z += b.z;

        return a;
    }

    inline Vector& operator-=(Vector& a, const Point& b) noexcept
    {
        a.x -= b.x;
        a.y -= b.y;
        a.z -= b.z;

        return a;
    }

    inline Point operator*(const Point& p, const double scalar) noexcept
    {
        return {p.x * scalar, p.y * scalar, p.z * scalar};
    }

    inline Point operator/(const Point& p, const double scalar)
    {
        if (scalar == 0.0)
            throw std::runtime_error("Division by zero is not allowed.");

        return {p.x / scalar, p.y / scalar, p.z / scalar};
    }

    template <typename T = Point>
    double magnitude(const T& u)
    {
        return unify::magnitude(u.x, u.y, u.z);
    }

    template <typename T = Point>
    double magnitude2(const T& u)
    {
        return unify::magnitude2(u.x, u.y, u.z);
    }

    template <typename T = Point>
    double distance2(const T& p, const T& q)
    {
        const double x = static_cast<double>(p.x) - static_cast<double>(q.x);
        const double y = static_cast<double>(p.y) - static_cast<double>(q.y);
        const double z = static_cast<double>(p.z) - static_cast<double>(q.z);

        return unify::magnitude2(x, y, z);
    }

    template <typename T = Point>
    double distance(const T& p, const T& q)
    {
        const double x = static_cast<double>(p.x) - static_cast<double>(q.x);
        const double y = static_cast<double>(p.y) - static_cast<double>(q.y);
        const double z = static_cast<double>(p.z) - static_cast<double>(q.z);

        return unify::magnitude(x, y, z);
    }

    template <typename T = Point>
    T normalize(const T& p)
    {
        double x = p.x;
        double y = p.y;
        double z = p.z;

        double squared = unify::magnitude2(x, y, z);

        // The square of the length can be too large or too small for a double.
        // Scale the vector first. The direction stays the same.
        if (!std::isnormal(squared))
        {
            const double scale = (std::max)({std::abs(x), std::abs(y), std::abs(z)});

            if (scale == 0.0)
                return p;

            x /= scale;
            y /= scale;
            z /= scale;

            squared = unify::magnitude2(x, y, z);
        }

        const auto invLength = 1.0 / std::sqrt(squared);

        return unify::convert<T>(Vector{x * invLength, y * invLength, z * invLength});
    }

    template <typename T = Point>
    double dot(const T& u, const T& v)
    {
        const auto dx = static_cast<double>(u.x) * static_cast<double>(v.x);
        const auto dy = static_cast<double>(u.y) * static_cast<double>(v.y);
        const auto dz = static_cast<double>(u.z) * static_cast<double>(v.z);

        return dx + dy + dz;
    }

    template <typename T = Point>
    T cross(const T& u, const T& v)
    {
        const Vector a(u), b(v);

        return unify::convert<T>(Vector{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x});
    }

    // Where a point lies relative to a direction, seen with the normal pointing at the viewer.
    enum class TurnDirection : int8_t
    {
        Right = 1,
        Left = -1,
        NoTurn = 0
    };

    // An exact number, kept as a sum of doubles. The last term is almost the whole value.
    // The terms before it hold what rounding took away, so nothing is lost.
    //
    // C++17 adaptation of Two_Sum and grow_expansion_zeroelim from Jonathan Richard Shewchuk's
    // public-domain predicates.c (1996). Components are ordered from least to most significant.
    // https://www.cs.cmu.edu/afs/cs/project/quake/public/code/predicates.c
    // Requires round-to-nearest arithmetic without reassociation (no fast-math).
    class Expansion
    {
    public:
        explicit Expansion(double value = 0.0)
        {
            add(value);
        }

        // The exact difference a - b, scaled by 2^exponent.
        Expansion(double a, double b, int exponent)
        {
            if (a == b)
                return;

            add(std::scalbn(a, exponent));
            add(-std::scalbn(b, exponent));
        }

        // The power of two that brings the largest coordinate to between 0.5 and 1.
        // Scaling by it keeps products and squares in range.
        template <typename T>
        static int shift(const T& first, const T& last, double distance = 0.0)
        {
            const auto extent = [](double x, double y)
            {
                return x == y ? 0.0 : (std::max)(std::abs(x), std::abs(y));
            };

            int exponent = 0;
            std::frexp((std::max)({extent(first.x, last.x), extent(first.y, last.y),
                                   extent(first.z, last.z), distance}), &exponent);

            return -exponent;
        }

        // The largest term. It has the same sign as the whole number.
        double leading() const
        {
            return terms.empty() ? 0.0 : terms.back();
        }

        // The number as one double, rounded.
        double value() const
        {
            double sum = 0.0;

            for (const double term : terms)
                sum += term;

            return sum;
        }

        friend Expansion operator+(Expansion a, const Expansion& b)
        {
            for (const double value : b.terms)
                a.add(value);

            return a;
        }

        friend Expansion operator-(Expansion a, const Expansion& b)
        {
            for (const double value : b.terms)
                a.add(-value);

            return a;
        }

        // A fused multiply-add recovers the part lost when the product was rounded.
        void addProduct(double x, double y)
        {
            const double product = x * y;
            add(std::fma(x, y, -product));
            add(product);
        }

        friend Expansion operator*(const Expansion& a, const Expansion& b)
        {
            Expansion result;

            for (const double x : a.terms)
            {
                for (const double y : b.terms)
                    result.addProduct(x, y);
            }

            return result;
        }

    private:
        // Add one double. Each step stores the rounding error of the sum as a term of its own.
        void add(double value)
        {
            if (value == 0.0)
                return;

            size_t count = 0;

            for (const double term : terms)
            {
                const double sum = value + term;
                const double part = sum - value;
                const double error = (value - (sum - part)) + (term - part);

                if (error != 0.0)
                    terms[count++] = error;

                value = sum;
            }

            terms.resize(count);

            if (value != 0.0)
                terms.push_back(value);
        }

        std::vector<double> terms;
    };

    // A vector of expansions. Its cross and dot products are exact.
    struct ExactVector
    {
        ExactVector(Expansion x, Expansion y, Expansion z) : x(std::move(x)), y(std::move(y)), z(std::move(z))
        {
        }

        template <typename T>
        explicit ExactVector(const T& p) : x(p.x), y(p.y), z(p.z)
        {
        }

        // The difference a - b, scaled by a power of two.
        template <typename T>
        static ExactVector difference(const T& a, const T& b, int exponent)
        {
            return {Expansion(a.x, b.x, exponent), Expansion(a.y, b.y, exponent), Expansion(a.z, b.z, exponent)};
        }

        Expansion x, y, z;
    };

    inline ExactVector cross(const ExactVector& u, const ExactVector& v)
    {
        return {u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x};
    }

    inline Expansion dot(const ExactVector& u, const ExactVector& v)
    {
        return u.x * v.x + u.y * v.y + u.z * v.z;
    }

    // The exact version of turnVectors. It calculates ((q - p) x (b - a)) . n from the original
    // coordinates without any rounding, and compares squared distances, so no square root is needed.
    template <typename T>
    TurnDirection exactTurn(const T& a, const T& b, const T& p, const T& q, const T& n, double tolerance)
    {
        // The tolerance is a distance, so it gets the same scale as q - p.
        const int su = Expansion::shift(a, b);
        const int sv = Expansion::shift(p, q, tolerance);

        const auto u = ExactVector::difference(b, a, su);
        const auto v = ExactVector::difference(q, p, sv);

        const auto side = unify::dot(unify::cross(v, u), ExactVector(n));

        if (side.leading() == 0.0)
            return TurnDirection::NoTurn;

        if (tolerance > 0.0)
        {
            const Expansion distance(std::scalbn(tolerance, sv));
            const auto length2 = unify::dot(u, u);

            if ((side * side - distance * distance * length2).leading() <= 0.0)
                return TurnDirection::NoTurn;
        }

        return side.leading() > 0.0 ? TurnDirection::Right : TurnDirection::Left;
    }

    // ((q - p) x (b - a)) . n in double, with the sum of the sizes of its terms before they cancel.
    struct SideEstimate
    {
        double value;
        double size;
    };

    // u is b - a and v is q - p.
    template <typename T>
    SideEstimate estimateSide(const Vector& u, const Vector& v, const T& n)
    {
        const double yz = v.y * u.z, zy = v.z * u.y;
        const double zx = v.z * u.x, xz = v.x * u.z;
        const double xy = v.x * u.y, yx = v.y * u.x;

        const double value = (yz - zy) * n.x + (zx - xz) * n.y + (xy - yx) * n.z;

        const double size = (std::abs(yz) + std::abs(zy)) * std::abs(n.x) +
                            (std::abs(zx) + std::abs(xz)) * std::abs(n.y) +
                            (std::abs(xy) + std::abs(yx)) * std::abs(n.z);

        return {value, size};
    }

    // Does the direction from p to q point to the right or to the left of the direction from a to b?
    // A fast calculation in double answers first. If rounding could change the answer, exactTurn decides.
    template <typename T>
    TurnDirection turnVectors(const T& a, const T& b, const T& p, const T& q, const T& n, double tolerance)
    {
        const auto u = Vector(b) - Vector(a);
        const auto v = Vector(q) - Vector(p);

        if (unify::zero(u, 0.0) || unify::zero(v, 0.0))
            return TurnDirection::NoTurn;

        const auto side = unify::estimateSide(u, v, n);

        const double length2 = unify::magnitude2(u);

        // The squared length is too small to be precise. Let the exact calculation decide.
        if (tolerance > 0.0 && length2 < (std::numeric_limits<double>::min)())
            return unify::exactTurn(a, b, p, q, n, tolerance);

        const double limit = tolerance > 0.0 ? tolerance * std::sqrt(length2) : 0.0;

        // The largest rounding error that the side value can have, measured from the sizes of the terms
        // before they cancel. The longest term uses two subtractions, two products and three sums. The
        // factor 16 also leaves room for rounding in this limit and in the distance comparison.
        constexpr double roundoff = 16.0 * std::numeric_limits<double>::epsilon();
        const double error = roundoff * (side.size + limit) + (std::numeric_limits<double>::min)();

        if (std::abs(side.value) > limit + error)
            return side.value > 0.0 ? TurnDirection::Right : TurnDirection::Left;

        if (std::abs(side.value) < limit - error)
            return TurnDirection::NoTurn;

        return unify::exactTurn(a, b, p, q, n, tolerance);
    }

    // Tells which side of the line through p with direction u the point q lies on.
    // Use a unit normal for distance tolerances. Zero tolerance tests the sign alone.
    template <typename T = Point>
    TurnDirection turn(const T& p, const T& u, const T& n, const T& q, double tolerance = epsilon)
    {
        return unify::turnVectors(T{0.0, 0.0, 0.0}, u, p, q, n, tolerance);
    }

    // Tells which side of the line from a to b the point q lies on. It takes both endpoints,
    // not the direction b - a, so that the exact calculation can start from the original coordinates.
    template <typename T = Point>
    TurnDirection turnOnLine(const T& a, const T& b, const T& n, const T& q, double tolerance = epsilon)
    {
        return unify::turnVectors(a, b, a, q, n, tolerance);
    }

    // The number of vertices, not counting a last vertex that repeats the first.
    template <typename T = Point>
    size_t sizePolygon(const std::vector<T>& polygon)
    {
        const auto n = polygon.size();

        if (n < 2)
            return 0;

        return unify::equal(polygon.front(), polygon.back()) ? n - 1 : n;
    }

    inline size_t nextIndex(const size_t n, const size_t index)
    {
        const auto i = index < n ? index : index % n;

        return i + 1 == n ? 0 : i + 1;
    }

    template <typename T = Point>
    void makeOpenPolygon(std::vector<T>& polygon)
    {
        if (!polygon.empty() && unify::equal(polygon.front(), polygon.back()))
            polygon.pop_back();
    }

    inline void makeOpenPolygon(std::vector<uint32_t>& polygon)
    {
        if (!polygon.empty() && polygon.front() == polygon.back())
            polygon.pop_back();
    }

    // Use the first triangle with enough area to define a normal.
    template <typename T = Point>
    T fastApproxNormalPolygon(const std::vector<T>& polygon, const T& area = {0.0, 0.0, 0.0})
    {
        const auto n = polygon.size();

        if (n < 3)
            return {0.0, 0.0, 1.0};

        const Vector p0(polygon[0]);

        for (size_t i = 1; i < n; ++i)
        {
            const Vector p1(polygon[i]);
            const auto u = p1 - p0;

            if (unify::magnitude2(u) <= epsilon2)
                continue;

            for (size_t j = i + 1; j < n; ++j)
            {
                const auto v = Vector(polygon[j]) - p1;

                if (unify::magnitude2(v) <= epsilon2)
                    continue;

                const auto normal = unify::cross(v, u);

                if (unify::dot(normal, normal) > epsilon4)
                {
                    // A triangle in a concave polygon can have the opposite winding.
                    const auto direction = unify::normalize(normal);
                    const auto facing = unify::dot(direction, Vector(area)) < 0.0 ? direction * -1.0 : direction;

                    return unify::convert<T>(facing);
                }
            }
        }

        return {0.0, 0.0, 1.0};
    }

    // The cross product (b - a) x (c - a) from the original coordinates. Nothing is rounded before
    // the final result is turned into doubles.
    inline Point preciseTriangleArea(const Point& a, const Point& b, const Point& c)
    {
        // Scale each edge up as far as is safe, so that small components are not lost when the edges
        // differ much in size. The 2 leaves room: a difference can be twice its largest coordinate,
        // and the cross product subtracts two such products.
        constexpr int target = std::numeric_limits<double>::max_exponent / 2 - 2;
        const int su = target + Expansion::shift(a, b);
        const int sv = target + Expansion::shift(a, c);

        const auto u = ExactVector::difference(b, a, su);
        const auto v = ExactVector::difference(c, a, sv);

        const auto area = unify::cross(u, v);

        const auto x = area.x.value();
        const auto y = area.y.value();
        const auto z = area.z.value();

        return {std::scalbn(x, -su - sv), std::scalbn(y, -su - sv), std::scalbn(z, -su - sv)};
    }

    // The cross product of the edges from p0. It points along the normal, and its length is twice the area.
    template <typename T = Point>
    T triangleAreaVector(const T& p0, const T& p1, const T& p2)
    {
        const Vector a(p0), b(p1), c(p2);

        const auto u = b - a;
        const auto v = c - a;

        auto area = unify::cross(u, v);

        // Nearly parallel edges amplify roundoff. This bound only selects the more precise calculation.
        constexpr double margin = 64.0 * std::numeric_limits<double>::epsilon();
        const double area2 = unify::magnitude2(area);
        const double limit = margin * (unify::magnitude2(u) * unify::magnitude2(v));
        const bool reliable = area2 > limit && std::isfinite(area2) && limit >= (std::numeric_limits<double>::min)();

        if (!reliable)
            area = unify::preciseTriangleArea(a, b, c);

        return unify::convert<T>(area);
    }

    // Twice the area of the polygon seen along one axis, from the original coordinates. x and y name
    // the two other coordinates. All products go into one expansion, so nothing is lost when they cancel.
    template <typename T, typename X, typename Y>
    double precisePolygonArea(const std::vector<T>& polygon, size_t n, X x, Y y)
    {
        double maxX = 0.0, maxY = 0.0;

        for (size_t i = 0; i < n; ++i)
        {
            maxX = (std::max)(maxX, std::abs(static_cast<double>(polygon[i].*x)));
            maxY = (std::max)(maxY, std::abs(static_cast<double>(polygon[i].*y)));
        }

        // Scale the two axes independently, leaving room for the sum of 2 * n products.
        int bits = 0;
        std::frexp(static_cast<double>(n), &bits);
        const int target = (std::numeric_limits<double>::max_exponent - bits - 2) / 2;

        const auto shift = [target](double largest)
        {
            int exponent = 0;
            std::frexp(largest, &exponent);
            return (std::min)(target - exponent, std::numeric_limits<double>::max_exponent - 1);
        };

        const int sx = shift(maxX), sy = shift(maxY);
        const double scaleX = std::scalbn(1.0, sx), scaleY = std::scalbn(1.0, sy);

        double px = (polygon[n - 1].*x) * scaleX;
        double py = (polygon[n - 1].*y) * scaleY;

        Expansion area;

        for (size_t i = 0; i < n; ++i)
        {
            const double qx = (polygon[i].*x) * scaleX;
            const double qy = (polygon[i].*y) * scaleY;

            area.addProduct(qx, py);
            area.addProduct(-px, qy);

            px = qx;
            py = qy;
        }

        return std::scalbn(area.value(), -sx - sy);
    }

    // True when rounding could have changed the sign or the size of one Newell sum. x and y are the
    // extents along the two other axes, and factor is the error bound relative to their product.
    inline bool areaUncertain(double area, double x, double y, double factor)
    {
        if (x == 0.0 || y == 0.0)
            return area != 0.0;

        const double error = factor * (x * y);
        return !std::isnormal(area) || std::abs(area) <= error;
    }

    // A vector along the polygon's normal. Its length is twice the area.
    // Sum Newell's terms relative to the first vertex to preserve small faces far from the origin.
    template <typename T = Point>
    T polygonAreaVector(const std::vector<T>& polygon)
    {
        const auto n = unify::sizePolygon(polygon);

        if (n < 3)
            return {0.0, 0.0, 0.0};

        // Polygon normals follow the clockwise winding convention.
        if (n == 3)
        {
            const Vector a(polygon[0]), b(polygon[1]), c(polygon[2]);
            const auto area = unify::triangleAreaVector(a, b, c) * -1.0;

            return {static_cast<decltype(T::x)>(area.x), static_cast<decltype(T::y)>(area.y),
                    static_cast<decltype(T::z)>(area.z)};
        }

        const Vector origin(polygon.front());
        Point previous{}, extent{};

        double ax = 0.0, ay = 0.0, az = 0.0;

        for (size_t i = 0; i < n; ++i)
        {
            const auto next = Vector(polygon[unify::nextIndex(n, i)]) - origin;

            extent.x = (std::max)(extent.x, std::abs(next.x));
            extent.y = (std::max)(extent.y, std::abs(next.y));
            extent.z = (std::max)(extent.z, std::abs(next.z));

            ax += (next.y - previous.y) * (next.z + previous.z);
            ay += (next.z - previous.z) * (next.x + previous.x);
            az += (next.x - previous.x) * (next.y + previous.y);

            previous = next;
        }

        // Each Newell term is bounded by four times the product of the two extents.
        // Allow for rounding the offsets, forming the term and summing n terms.
        const double count = static_cast<double>(n);
        const double factor = 4.0 * count * (count + 8.0) * std::numeric_limits<double>::epsilon();

        if (unify::areaUncertain(ax, extent.y, extent.z, factor))
            ax = unify::precisePolygonArea(polygon, n, &T::y, &T::z);

        if (unify::areaUncertain(ay, extent.z, extent.x, factor))
            ay = unify::precisePolygonArea(polygon, n, &T::z, &T::x);

        if (unify::areaUncertain(az, extent.x, extent.y, factor))
            az = unify::precisePolygonArea(polygon, n, &T::x, &T::y);

        return {static_cast<decltype(T::x)>(ax), static_cast<decltype(T::y)>(ay),
                static_cast<decltype(T::z)>(az)};
    }

    // The unit normal of the polygon, or (0, 0, 1) when the polygon has no area to take it from.
    template <typename T = Point>
    T normalPolygon(const std::vector<T>& polygon)
    {
        const auto area = unify::polygonAreaVector(polygon);

        if (unify::dot(area, area) <= epsilon4)
        {
            // Three points on one line have no normal. A new cross product in double could invent one from rounding.
            if (unify::zero(area, 0.0) && unify::sizePolygon(polygon) == 3)
                return {0.0, 0.0, 1.0};

            return unify::fastApproxNormalPolygon(polygon, area);
        }

        return unify::normalize(area);
    }

    // A vector at right angles to the normal.
    template <typename T = Point>
    T orthogonal(const T& normal)
    {
        const T x = {1.0, 0.0, 0.0};
        const T y = {0.0, 1.0, 0.0};

        if (normal.x == 0.0 && normal.y == 0.0)
            return x;

        return std::abs(normal.x) < std::abs(normal.y) ? unify::cross(normal, x) : unify::cross(normal, y);
    }

    // Our Newell sum points along the supplied normal for clockwise winding.
    template <typename T = Point>
    bool clockwiseOriented(const std::vector<T>& polygon, const T& normal)
    {
        return unify::dot(unify::polygonAreaVector(polygon), normal) > 0.0;
    }

    template <typename T = Point>
    void makeClockwiseOrientation(std::vector<T>& polygon, const T& normal)
    {
        if (unify::dot(unify::polygonAreaVector(polygon), normal) < 0.0)
            std::reverse(polygon.begin(), polygon.end());
    }

    //-------------------------------------------------------------------------------------------------------

    // Tests whether point q lies inside the sector at p that is swept from vector u to vector v.
    template <typename T = Point>
    bool pointInSector(const T& p, const T& u, const T& v, const T& q, const T& normal)
    {
        const auto insideU = unify::turn(p, u, normal, q) != TurnDirection::Right;
        const auto insideV = unify::turn(p, v, normal, q) != TurnDirection::Left;

        if (insideU == insideV)
            return insideU;

        // The point passed only one of the two tests. Then it is inside only if the sector is wider
        // than half a turn. That is tested by sign alone, without a tolerance.
        return unify::turn(T{0.0, 0.0, 0.0}, u, normal, v, 0.0) == TurnDirection::Right;
    }

    // Compare the projections of two segments (a to b and c to d) on one coordinate axis.
    // Each projection may extend by epsilon toward the other, so the gap must exceed 2 * epsilon.
    // A true result on any axis rules out an intersection. A false result is inconclusive.
    inline bool separated(double a, double b, double c, double d)
    {
        return (std::min)(a, b) - (std::max)(c, d) > 2.0 * epsilon ||
               (std::min)(c, d) - (std::max)(a, b) > 2.0 * epsilon;
    }

    // Scale extreme vectors by powers of two before taking cross products.
    inline int scaleDirection(Vector& v)
    {
        if (std::isnormal(unify::magnitude2(v)) || unify::zero(v, 0.0))
            return 0;

        constexpr int target = std::numeric_limits<double>::max_exponent / 2 - 2;
        const int shift = Expansion::shift(Vector{}, v);
        const int power = shift < 0 ? shift + target : shift;

        v.x = std::scalbn(v.x, power);
        v.y = std::scalbn(v.y, power);
        v.z = std::scalbn(v.z, power);

        return power;
    }

    // Given offset = p2 - p1, find t1 and t2 that minimize the distance between
    // p1 + t1 * u and p2 + t2 * v. Both lines are infinite, so t1 and t2 may lie outside [0, 1].
    // Parallel lines have no unique closest pair. A true result may describe skew lines.
    // The optional unit normal is perpendicular to both directions.
    inline bool closestPointParameters(Vector offset, Vector u, Vector v, double& t1, double& t2,
                                       Vector* plane = nullptr)
    {
        const int shift = unify::scaleDirection(offset);
        const int du = unify::scaleDirection(u) - shift;
        const int dv = unify::scaleDirection(v) - shift;

        const auto n = unify::triangleAreaVector(Vector{}, u, v);

        if (unify::zero(n, 0.0))
            return false;

        // Project onto a unit normal so a small nonzero cross product is never squared here.
        const auto normal = unify::normalize(n);
        const auto denom = unify::dot(n, normal);

        const double first = unify::dot(unify::triangleAreaVector(Vector{}, offset, v), normal) / denom;
        const double second = unify::dot(unify::triangleAreaVector(Vector{}, offset, u), normal) / denom;

        t1 = du == 0 ? first : std::scalbn(first, du);
        t2 = dv == 0 ? second : std::scalbn(second, dv);

        if (!std::isfinite(t1) || !std::isfinite(t2))
        {
            t1 = t2 = 0.0;
            return false;
        }

        if (plane)
            *plane = normal;

        return true;
    }

    // Finds the closest points on two lines, p1 + t1 * v1 and p2 + t2 * v2.
    // False when a direction is too short or the lines are parallel.
    template <typename T = Point>
    bool intersect(const T& p1, const T& v1, const T& p2, const T& v2, double& t1, double& t2)
    {
        t1 = t2 = 0.0;

        const Vector u(v1);
        const Vector v(v2);

        const auto uu = unify::dot(u, u);
        const auto vv = unify::dot(v, v);

        if (uu <= epsilon2 || vv <= epsilon2)
            return false;

        const auto offset = Vector(p2) - Vector(p1);
        return unify::closestPointParameters(offset, u, v, t1, t2);
    }

    // At a projected crossing the gap along the normal is
    // |(c - a) . (u x v)| / |unit(normal) . (u x v)|. Compare before division.
    inline bool crossingWithinTolerance(const Vector& a, const Vector& b, const Vector& c, const Vector& d,
                                        const Vector& normal)
    {
        const int su = Expansion::shift(a, b);
        const int sv = Expansion::shift(c, d);
        const int sw = Expansion::shift(a, c, epsilon);

        const auto u = ExactVector::difference(b, a, su);
        const auto v = ExactVector::difference(d, c, sv);
        const auto w = ExactVector::difference(c, a, sw);

        const auto perpendicular = unify::cross(u, v);
        const auto gap = unify::dot(w, perpendicular);

        if (gap.leading() == 0.0)
            return true;

        const ExactVector n(normal);
        const auto projection = unify::dot(n, perpendicular);
        const auto length2 = unify::dot(n, n);

        const Expansion distance(std::scalbn(epsilon, sw));
        const auto limit = distance * projection;
        return (gap * gap * length2 - limit * limit).leading() <= 0.0;
    }

    // Test the original endpoints before accepting a crossing computed from rounded directions.
    inline bool crossesLine(const Vector& a, const Vector& b, const Vector& c, const Vector& d, const Vector& normal)
    {
        const auto start = unify::turnOnLine(a, b, normal, c, 0.0);
        const auto end = unify::turnOnLine(a, b, normal, d, 0.0);

        if (start != end)
            return true;

        if (start == TurnDirection::NoTurn)
            return false;

        // Both endpoints are on the same side. Accept when the segment, extended by at most epsilon, reaches the line.
        const auto first = std::abs(unify::dot(unify::triangleAreaVector(a, b, c), normal));
        const auto last = std::abs(unify::dot(unify::triangleAreaVector(a, b, d), normal));

        if (first == last)
            return false;

        const auto ratio = (std::min)(first, last) / (std::max)(first, last);
        return ratio <= epsilon / (unify::magnitude(d - c) + epsilon);
    }

    // True when the line parameter t lies on the segment, or beyond its end by at most epsilon.
    // v is the vector of the segment.
    inline bool onSegment(double t, const Vector& v)
    {
        if (t >= 0.0 && t <= 1.0)
            return true;

        // Convert the excess fraction to a distance along the segment.
        const auto excess = t < 0.0 ? t : t - 1.0;
        return excess * excess * unify::dot(v, v) <= epsilon2;
    }

    // True when the closest points of two lines, at v1 * t1 and offset + v2 * t2, are within epsilon of each other.
    inline bool closestPointsMeet(const Vector& v1, const Vector& v2, const Vector& offset, double t1, double t2)
    {
        const auto dx = v1.x * t1 - v2.x * t2 - offset.x;
        const auto dy = v1.y * t1 - v2.y * t2 - offset.y;
        const auto dz = v1.z * t1 - v2.z * t2 - offset.z;

        return unify::magnitude2(dx, dy, dz) <= epsilon2;
    }

    // Nearly parallel segments can cross even when the line parameters are unreliable.
    // Compare signs without a distance tolerance so a shallow crossing survives.
    template <typename T>
    bool crossesWithoutParameters(const T& l1, const T& l2, const T& s1, const T& s2, const T& normal)
    {
        const auto straddles = [&normal](const T& p, const T& q, const T& r, const T& s)
        {
            return unify::turnOnLine(p, q, normal, r, 0.0) != unify::turnOnLine(p, q, normal, s, 0.0);
        };

        if (!straddles(l1, l2, s1, s2) || !straddles(s1, s2, l1, l2))
            return false;

        return unify::crossingWithinTolerance(Vector(l1), Vector(l2), Vector(s1), Vector(s2), Vector(normal));
    }

    // Tests whether the segments from l1 to l2 and from s1 to s2 cross each other, within epsilon.
    template <typename T = Point>
    bool lineIntersectLine(const T& l1, const T& l2, const T& s1, const T& s2, const T& normal)
    {
        if (unify::separated(l1.x, l2.x, s1.x, s2.x) || unify::separated(l1.y, l2.y, s1.y, s2.y) ||
            unify::separated(l1.z, l2.z, s1.z, s2.z))
        {
            return false;
        }

        const Vector a(l1), b(l2);
        const Vector c(s1), d(s2);

        const auto v1 = b - a;
        const auto v2 = d - c;

        if (unify::magnitude2(v1) <= epsilon2 || unify::magnitude2(v2) <= epsilon2)
            return false;

        const auto offset = c - a;
        double t1 = 0.0, t2 = 0.0;
        Vector plane;

        if (unify::closestPointParameters(offset, v1, v2, t1, t2, &plane) &&
            unify::onSegment(t1, v1) && unify::onSegment(t2, v2) &&
            unify::closestPointsMeet(v1, v2, offset, t1, t2))
        {
            return unify::crossesLine(a, b, c, d, plane) && unify::crossesLine(c, d, a, b, plane);
        }

        return unify::crossesWithoutParameters(l1, l2, s1, s2, normal);
    }

    // True when p lies within epsilon of the segment from l1 to l2.
    template <typename T = Point>
    bool pointOnLine(const T& p, const T& l1, const T& l2)
    {
        if (unify::separated(l1.x, l2.x, p.x, p.x) || unify::separated(l1.y, l2.y, p.y, p.y) ||
            unify::separated(l1.z, l2.z, p.z, p.z))
        {
            return false;
        }

        const Vector a(l1), b(l2), point(p);

        const auto u = b - a;
        const auto v = point - a;

        // Before the start or past the end, p is measured against that endpoint. Testing from each
        // endpoint avoids a projection that rounding could move from inside the segment to its end.
        if (unify::dot(v, u) <= 0.0)
            return unify::dot(v, v) <= epsilon2;

        const auto w = point - b;

        if (unify::dot(w, u) >= 0.0)
            return unify::dot(w, w) <= epsilon2;

        // Between the endpoints, the distance to the line is the area divided by the length.
        const auto area = unify::triangleAreaVector(a, b, point);
        return unify::magnitude(area) <= epsilon * unify::magnitude(u);
    }

    // True when the segment from l1 to l2 crosses or touches an edge of the polygon.
    // An endpoint that is a vertex of the polygon is marked with l1BelongsToPolygon or
    // l2BelongsToPolygon, so that its own two edges are skipped.
    // An open polygon has no edge from the last vertex back to the first.
    template <typename P = Point>
    bool lineIntersectPolygon(const std::vector<P>& polygon, const P& l1, const P& l2, const P& normal,
                              const bool l1BelongsToPolygon = false, const bool l2BelongsToPolygon = false,
                              const bool open = false)
    {
        const auto n = polygon.size();

        if (n < 2)
            return false;

        const auto end = open ? n - 1 : n;

        for (size_t i = 0; i < end; ++i)
        {
            const auto& s1 = polygon[i];
            const auto& s2 = polygon[unify::nextIndex(n, i)];

            if (unify::equal(s1, s2))
                continue;

            if (l1BelongsToPolygon && (unify::equal(l1, s1) || unify::equal(l1, s2)))
                continue;

            if (l2BelongsToPolygon && (unify::equal(l2, s1) || unify::equal(l2, s2)))
                continue;

            if (unify::lineIntersectLine(l1, l2, s1, s2, normal))
                return true;

            if (unify::pointOnLine(l1, s1, s2))
                return true;

            if (unify::pointOnLine(l2, s1, s2))
                return true;
        }

        return false;
    }

    // The area-weighted centroid of a planar polygon, from a triangle fan.
    template <typename P = Point>
    P centroidPolygon(const std::vector<P>& polygon, const P& normal)
    {
        const auto n = polygon.size();

        if (polygon.empty())
            return {};

        if (n < 3)
        {
            if (n == 1)
                return polygon.front();

            const auto middle = (Vector(polygon.front()) + Vector(polygon.back())) * 0.5;

            return unify::convert<P>(middle);
        }

        // Accumulate offsets to preserve small details far from the origin.
        const Vector origin(polygon[0]);
        const auto direction = unify::normalize(Vector(normal));

        auto u = Vector(polygon[1]) - origin;

        auto twiceArea = 0.0;
        Vector weightedSum{};

        for (size_t i = 2; i < n; ++i)
        {
            const auto v = Vector(polygon[i]) - origin;
            const auto weight = unify::dot(unify::cross(u, v), direction);

            weightedSum += (u + v) * weight;
            twiceArea += weight;

            u = v;
        }

        // Without area there is no centroid. With a unit normal the doubled area is a length squared,
        // so it is compared with epsilon squared.
        if (std::abs(twiceArea) <= epsilon2)
            return {};

        const auto invArea = 1.0 / (3.0 * twiceArea);

        const Vector centroid{origin.x + weightedSum.x * invArea, origin.y + weightedSum.y * invArea,
                              origin.z + weightedSum.z * invArea};

        return unify::convert<P>(centroid);
    }

    // The nearest vertex that p can see: no edge of the polygon lies between them.
    // Returns invalidIndex when there is none.
    template <typename P = Point>
    size_t getClosestVertex(const std::vector<P>& polygon, const P& p, const P& normal)
    {
        const auto n = polygon.size();

        if (n < 2)
            return invalidIndex;

        auto nearestDistance2 = (std::numeric_limits<double>::max)();
        auto nearestVertex = invalidIndex;

        for (size_t i = 0; i < n; ++i)
        {
            const P& q = polygon[i];

            const auto d2 = unify::distance2(p, q);

            if (d2 < nearestDistance2)
            {
                if (unify::lineIntersectPolygon(polygon, q, p, normal, true, false, false))
                    continue;

                nearestDistance2 = d2;
                nearestVertex = i;
            }
        }

        return nearestVertex;
    }

    // The nearest pair of vertices, one from each polygon, with no edge of either polygon between them.
    // Returns invalidIndex twice when there is none.
    template <typename P = Point>
    std::pair<size_t, size_t> getClosestVertex(const std::vector<P>& polygonA, const std::vector<P>& polygonB,
                                               const P& normal)
    {
        if (polygonA.empty() || polygonB.empty())
            return {invalidIndex, invalidIndex};

        auto nearestDistance2 = (std::numeric_limits<double>::max)();
        auto nearestVertex = std::pair(invalidIndex, invalidIndex);

        for (size_t i = 0; i < polygonA.size(); ++i)
        {
            const auto& q = polygonA[i];

            const auto j = unify::getClosestVertex(polygonB, q, normal);

            if (j == invalidIndex)
                continue;

            const auto& p = polygonB[j];

            const auto d2 = unify::distance2(p, q);

            if (d2 < nearestDistance2)
            {
                if (unify::lineIntersectPolygon(polygonA, q, p, normal, true, false, false))
                    continue;

                nearestDistance2 = d2;

                nearestVertex.first = i;
                nearestVertex.second = j;
            }
        }

        return nearestVertex;
    }

    //-------------------------------------------------------------------------------------------------------
    // Internal helper struct for unifying polygon with interior holes
    //-------------------------------------------------------------------------------------------------------

    // A list of points. A point can be excluded, so that it takes no further bridge.
    template <typename P>
    struct Points
    {
        Points() = default;

        Points(std::vector<P>&& points)
        {
            set(std::move(points));
        }

        bool empty() const
        {
            return _points.empty();
        }

        size_t size() const
        {
            return _points.size();
        }

        void exclude(const size_t index)
        {
            _exclude[index] = 1;
        }

        void include(const size_t index)
        {
            _exclude[index] = 0;
        }

        bool isExcluded(const size_t index) const
        {
            return _exclude[index] != 0;
        }

        P& operator[](const size_t index)
        {
            return _points[index];
        }

        const P& operator[](const size_t index) const
        {
            return _points[index];
        }

        void set(std::vector<P>&& list)
        {
            clear();

            _points = std::move(list);
            _exclude.resize(_points.size(), 0);
        }

        void set(std::vector<uint32_t>& list, std::vector<P>& points, const bool unifiedPolygon = false)
        {
            clear();

            _points.resize(list.size());
            _exclude.resize(_points.size());

            if (unifiedPolygon)
            {
                std::unordered_map<uint32_t, int> count;

                for (const uint32_t index : list)
                    ++count[index];

                for (size_t i = 0; i < list.size(); ++i)
                {
                    _points[i] = points[list[i]];

                    if (count[list[i]] > 1)
                        _exclude[i] = 1;
                    else
                        _exclude[i] = 0;
                }
            }
            else
            {
                for (size_t i = 0; i < list.size(); ++i)
                {
                    _points[i] = points[list[i]];
                    _exclude[i] = 0;
                }
            }
        }

        size_t append(const P& point)
        {
            _points.push_back(point);
            _exclude.push_back(0);
            return _points.size() - 1;
        }

        const std::vector<P>& data() const
        {
            return _points;
        }

      private:
        void clear()
        {
            _points.clear();
            _exclude.clear();
        }

        std::vector<P> _points;
        std::vector<uint8_t> _exclude;
    };

    // A hole, placed at its center. prev is the hole vertex where the bridge from the previous hole or
    // from the exterior arrives. next is the vertex where the bridge to the next hole leaves.
    template <typename P = Point>
    struct Center : P
    {
        Center() : P(), next(invalidIndex), prev(invalidIndex)
        {
        }

        Center(const P& point) : P(point), next(invalidIndex), prev(invalidIndex)
        {
        }

        size_t next;
        size_t prev;

        std::vector<uint32_t> polygon;
    };

    // A bridge between two vertices: its squared length, and the vertex at each end.
    struct NeighborLink
    {
        double distance;
        size_t prev;
        size_t next;
    };

    template <typename P = Point>
    struct PolygonContours
    {
        PolygonContours(PolygonContours& contours, bool checkWindings) : normal(contours.normal), unifiedPolygon(true)
        {
            if (unify::zero(normal, 0.0))
                throw std::runtime_error("Normal not defined");

            if (contours.unifyPolygon.empty())
                throw std::runtime_error("Empty exterior indices");

            if (contours.unifyPoints.empty())
                throw std::runtime_error("Empty exterior points");

            if (contours.polygons.empty())
                throw std::runtime_error("Empty interior points");

            processPolygons(contours, checkWindings);
        }

        PolygonContours(std::vector<P>& exteriorPolygon, std::vector<std::vector<P>>& interiorPolygon,
                        bool checkWindings)
            : unifiedPolygon(false)
        {
            if (exteriorPolygon.empty())
                throw std::runtime_error("Empty exterior points");

            if (interiorPolygon.empty())
                throw std::runtime_error("Empty interior points");

            normal = unify::normalPolygon(exteriorPolygon);

            processPolygons(exteriorPolygon, interiorPolygon, checkWindings);
        }

        PolygonContours(std::vector<P>& exteriorPolygon, std::vector<std::vector<P>>& interiorPolygon, const P& n,
                        bool checkWindings)
            : normal(unify::normalize(n)), unifiedPolygon(false)
        {
            if (unify::zero(normal, 0.0))
                throw std::runtime_error("Normal not defined");

            if (exteriorPolygon.empty())
                throw std::runtime_error("Empty exterior points");

            if (interiorPolygon.empty())
                throw std::runtime_error("Empty interior points");

            // The sector tests need a normal that points the same way as the one normalPolygon gives the exterior.
            if (unify::dot(unify::polygonAreaVector(exteriorPolygon), normal) < 0.0)
                normal = unify::convert<P>(Vector(normal) * -1.0);

            processPolygons(exteriorPolygon, interiorPolygon, checkWindings);
        }

        PolygonContours(const PolygonContours&) = delete;
        PolygonContours& operator=(const PolygonContours&) = delete;
        PolygonContours& operator=(PolygonContours&&) = delete;

        bool empty() const
        {
            return polygons.empty();
        }

      private:
        void processPolygons(PolygonContours& contours, bool checkWindings)
        {
            processPolygons(contours.unifyPolygon, contours.unifyPoints, contours.polygons, checkWindings);
        }

        void processPolygons(std::vector<uint32_t>& exteriorPolygon, std::vector<P>& exteriorPoints,
                             std::vector<std::vector<P>>& interiorPolygon, bool checkWindings)
        {
            checkPolygon(exteriorPolygon);
            checkPolygon(interiorPolygon);

            if (exteriorPolygon.empty())
                return;

            points.set(exteriorPolygon, exteriorPoints, unifiedPolygon);
            polygons = std::move(interiorPolygon);

            exteriorPolygon.clear();
            interiorPolygon.clear();

            processPolygons(checkWindings);
        }

        void processPolygons(std::vector<P>& exteriorPolygon, std::vector<std::vector<P>>& interiorPolygon,
                             bool checkWindings)
        {
            checkPolygon(exteriorPolygon);
            checkPolygon(interiorPolygon);

            removeNestedPolygons(interiorPolygon);

            if (exteriorPolygon.empty())
                return;

            points.set(std::move(exteriorPolygon));
            polygons = std::move(interiorPolygon);

            exteriorPolygon.clear();
            interiorPolygon.clear();

            processPolygons(checkWindings);
        }

        void processPolygons(bool checkWindings)
        {
            if (points.empty())
                return;

            if (polygons.empty())
                return;

            if (checkWindings)
                orientHoles();

            std::vector<Center<P>> polygonCenters;

            polygonCenters.reserve(polygons.size());

            for (const auto& polygon : polygons)
                polygonCenters.emplace_back(unify::centroidPolygon(polygon, normal));

            centers.set(std::move(polygonCenters));

            centerNeighbors.resize(centers.size());

            createListOfCenters();

            extendListOfCenters();

            centerNeighbors.clear();

            prepareCenters();

            unifyPolygons();

            removeEmptyPolygons(polygons);
        }

        // A hole runs the opposite way of the exterior polygon.
        void orientHoles()
        {
            for (auto& polygon : polygons)
            {
                if (unify::clockwiseOriented(polygon, normal))
                    std::reverse(polygon.begin(), polygon.end());
            }
        }

        template <typename T>
        static void checkPolygon(std::vector<T>& polygon)
        {
            if (polygon.size() < 3)
            {
                polygon.clear();
                return;
            }

            unify::makeOpenPolygon(polygon);

            if (polygon.size() < 3)
                polygon.clear();
        }

        static void checkPolygon(std::vector<std::vector<P>>& polygons)
        {
            for (auto& polygon : polygons)
                checkPolygon(polygon);

            removeEmptyPolygons(polygons);
        }

        static void removeEmptyPolygons(std::vector<std::vector<P>>& polygons)
        {
            const auto end = std::remove_if(polygons.begin(), polygons.end(), [](const auto& polygon)
            {
                return polygon.empty();
            });
            polygons.erase(end, polygons.end());
        }

        // True when p lies inside the polygon. A ray from an inside point crosses the polygon an odd
        // number of times. The polygon and the point are seen along the normal, where u and v span the plane.
        static bool pointInsidePolygon(const std::vector<P>& polygon, const P& p, const P& u, const P& v) noexcept
        {
            // Measure from p, in double. Coordinates far from the origin then keep their precision.
            const auto along = [&p](const P& q, const P& axis)
            {
                const double x = static_cast<double>(q.x) - static_cast<double>(p.x);
                const double y = static_cast<double>(q.y) - static_cast<double>(p.y);
                const double z = static_cast<double>(q.z) - static_cast<double>(p.z);

                return x * axis.x + y * axis.y + z * axis.z;
            };

            bool inside(false);

            const auto n = polygon.size();

            for (size_t i = 0; i < n; ++i)
            {
                const auto& a = polygon[i];
                const auto& b = polygon[unify::nextIndex(n, i)];

                const auto av = along(a, v);
                const auto bv = along(b, v);

                if ((av > 0.0) == (bv > 0.0))
                    continue;

                const auto au = along(a, u);
                const auto bu = along(b, u);

                if (au + (bu - au) * av / (av - bv) > 0.0)
                    inside = !inside;
            }

            return inside;
        }

        // True when every point of inner lies inside outer.
        static bool polygonInsidePolygon(const std::vector<P>& inner, const std::vector<P>& outer, const P& u,
                                         const P& v) noexcept
        {
            for (const auto& point : inner)
            {
                if (!pointInsidePolygon(outer, point, u, v))
                    return false;
            }

            return true;
        }

        // A hole inside another hole opens nothing more in the polygon, and cannot be
        // connected without crossing the hole around it.
        void removeNestedPolygons(std::vector<std::vector<P>>& holes) const
        {
            if (holes.size() < 2)
                return;

            const auto u = unify::orthogonal(normal);
            const auto v = unify::cross(normal, u);

            for (auto& polygon : holes)
            {
                for (const auto& other : holes)
                {
                    // Skip emptied holes. What lay inside one also lies inside the hole that emptied it,
                    // and that is tested as well. Of two equal holes the first is emptied and the last stays.
                    if (&other == &polygon || other.empty())
                        continue;

                    if (!polygonInsidePolygon(polygon, other, u, v))
                        continue;

                    polygon.clear();
                    break;
                }
            }

            removeEmptyPolygons(holes);
        }

        // The hole center nearest to an exterior point, among those it can see. Returns invalidIndex if none.
        // Visibility is tested only for a candidate closer than the best one so far.
        size_t getNearestVisibleCenter(const size_t pointIndex) const
        {
            if (points.isExcluded(pointIndex))
                return invalidIndex;

            const auto& p = points[pointIndex];

            auto nearest = invalidIndex;
            auto nearestDistance2 = 0.0;

            for (size_t i = 0; i < centers.size(); ++i)
            {
                const P& c = centers[i];
                const auto distance = unify::distance2(p, c);

                if (nearest != invalidIndex && distance >= nearestDistance2)
                    continue;

                if (unify::lineIntersectPolygon(points.data(), p, c, normal, true, false, false))
                    continue;

                nearestDistance2 = distance;
                nearest = i;
            }

            return nearest;
        }

        // List the other holes by distance from this one. Done once, when the hole joins a chain
        // and is no longer a target.
        void computeCenterNeighbors(const size_t index)
        {
            std::vector<std::pair<decltype(P::x), size_t>> sorted;
            sorted.reserve(centerNeighbors.size());

            const P& center = centers[index];

            for (size_t i = 0; i < centerNeighbors.size(); ++i)
            {
                if (centers.isExcluded(i))
                    continue;

                const P& neighbor = centers[i];
                sorted.emplace_back(unify::distance2(center, neighbor), i);
            }

            std::sort(sorted.begin(), sorted.end());

            // The nearest neighbor goes last, so that pop_back() takes it first.
            auto& list = centerNeighbors[index];
            list.reserve(sorted.size());

            for (auto it = sorted.rbegin(); it != sorted.rend(); ++it)
                list.push_back(it->second);
        }

        // True when the neighbor is not connected yet and no edge lies between the two centers.
        // Tested only when needed, because the neighbor may be connected by then.
        bool isVisibleNeighbor(const size_t index, const size_t neighbor) const
        {
            if (centers.isExcluded(neighbor))
                return false;

            const P& ci = centers[index];
            const P& cj = centers[neighbor];
            return !unify::lineIntersectPolygon(points.data(), ci, cj, normal, false, false, false);
        }

        size_t getNearestNeighbor(std::vector<std::vector<size_t>>& list, const size_t index) const
        {
            auto& neighborList = list[index];

            while (!neighborList.empty())
            {
                const auto neighbor = neighborList.back();

                neighborList.pop_back();

                if (!isVisibleNeighbor(index, neighbor))
                    continue;

                return neighbor;
            }

            return invalidIndex;
        }

        bool neighborListIsEmpty(const std::vector<std::vector<size_t>>& list, const size_t index) const
        {
            // A hole that is not connected yet has no list. Test all the others directly, without sorting.
            if (!centers.isExcluded(index))
            {
                for (size_t i = 0; i < list.size(); ++i)
                {
                    if (i != index && isVisibleNeighbor(index, i))
                        return false;
                }

                return true;
            }

            const auto& neighbors = list[index];

            for (auto it = neighbors.rbegin(); it != neighbors.rend(); ++it)
            {
                if (isVisibleNeighbor(index, *it))
                    return false;
            }

            return true;
        }

        bool neighborListIsEmpty(const std::vector<std::vector<size_t>>& list) const
        {
            for (size_t index = 0; index < list.size(); ++index)
            {
                if (!neighborListIsEmpty(list, index))
                    return false;
            }

            return true;
        }

        bool lineIntersectPolygons(const P& l1, const P& l2, const size_t excludePolygonIndexA,
                                   const size_t excludePolygonIndexB = invalidIndex) const
        {
            for (size_t index = 0; index < polygons.size(); ++index)
            {
                if (index == excludePolygonIndexA || index == excludePolygonIndexB)
                    continue;

                if (!unify::lineIntersectPolygon(polygons[index], l1, l2, normal, false, false, false))
                    continue;

                return true;
            }

            return false;
        }

        bool nearestVertexBetweenExteriorAndPolygonIntersectOtherPolygons(const size_t exteriorVertex,
                                                                          const size_t polygon,
                                                                          const size_t vertex) const
        {
            const auto& pointA = points[exteriorVertex];
            const auto& pointB = polygons[polygon][vertex];

            if (unify::lineIntersectPolygon(points.data(), pointA, pointB, normal, true, false, false))
                return true;

            return lineIntersectPolygons(pointA, pointB, polygon);
        }

        bool nearestVertexBetweenPolygonsIntersectOtherPolygons(const size_t polygonA, const size_t vertexA,
                                                                const size_t polygonB, const size_t vertexB) const
        {
            const auto& pointA = polygons[polygonA][vertexA];
            const auto& pointB = polygons[polygonB][vertexB];

            if (unify::lineIntersectPolygon(points.data(), pointA, pointB, normal, false, false, false))
                return true;

            return lineIntersectPolygons(pointA, pointB, polygonA, polygonB);
        }

        bool lineIntersectListOfCenters(const size_t exteriorVertex, const size_t polygon, const size_t vertex) const
        {
            const auto& pointA = points[exteriorVertex];
            const auto& pointB = polygons[polygon][vertex];

            for (size_t index = 0; index < listOfCenters.size(); ++index)
            {
                const auto& list = listOfCenters[index];

                if (list.size() < 2)
                    continue;

                for (size_t i = 0; i < list.size() - 1; ++i)
                {
                    const auto centerItemIndex = list[i + 0];
                    const auto centerNextIndex = list[i + 1];

                    if (centerItemIndex == polygon || centerNextIndex == polygon)
                        continue;

                    const auto& centerItem = centers[centerItemIndex];
                    const auto& centerNext = centers[centerNextIndex];

                    const auto& centerNextPoint = polygons[centerNextIndex][centerNext.prev];

                    if (i == 0)
                    {
                        const auto& centerItemPoint = points[centerItem.next];

                        if (unify::lineIntersectLine(pointA, pointB, centerItemPoint, centerNextPoint, normal))
                            return true;
                    }
                    else
                    {
                        const auto& centerItemPoint = polygons[centerItemIndex][centerItem.next];

                        if (unify::lineIntersectLine(pointA, pointB, centerItemPoint, centerNextPoint, normal))
                            return true;
                    }
                }
            }

            return false;
        }

        bool lineIntersectListOfCenters(const size_t polygonA, const size_t vertexA, const size_t polygonB,
                                        const size_t vertexB) const
        {
            const auto& pointA = polygons[polygonA][vertexA];
            const auto& pointB = polygons[polygonB][vertexB];

            for (size_t index = 0; index < listOfCenters.size(); ++index)
            {
                const auto& list = listOfCenters[index];

                if (list.size() < 2)
                    continue;

                for (size_t i = 0; i < list.size() - 1; ++i)
                {
                    const auto centerItemIndex = list[i + 0];
                    const auto centerNextIndex = list[i + 1];

                    if (centerItemIndex == polygonA || centerNextIndex == polygonA)
                        continue;

                    if (centerItemIndex == polygonB || centerNextIndex == polygonB)
                        continue;

                    const auto& centerItem = centers[centerItemIndex];
                    const auto& centerNext = centers[centerNextIndex];

                    const auto& centerNextPoint = polygons[centerNextIndex][centerNext.prev];

                    if (i == 0)
                    {
                        const auto& centerItemPoint = points[centerItem.next];

                        if (unify::lineIntersectLine(pointA, pointB, centerItemPoint, centerNextPoint, normal))
                            return true;
                    }
                    else
                    {
                        const auto& centerItemPoint = polygons[centerItemIndex][centerItem.next];

                        if (unify::lineIntersectLine(pointA, pointB, centerItemPoint, centerNextPoint, normal))
                            return true;
                    }
                }
            }

            return false;
        }

        // True when a bridge from an exterior point to bridgeEnd leaves through the inside of the polygon,
        // in the sector between the point's two edges. In a unified polygon the two points at the end of a
        // bridge share a position. Each has a sector of its own, and only one of them can take a new bridge.
        bool bridgeInsideExterior(const size_t exteriorVertex, const P& bridgeEnd) const
        {
            const auto n = points.size();

            const auto& item = points[exteriorVertex];

            auto prevIndex = exteriorVertex;
            auto nextIndex = exteriorVertex;

            // Step back and forward to the nearest points that are not at the same position as the point.
            for (size_t i = 1; i < n && unify::equal(points[prevIndex], item); ++i)
                prevIndex = prevIndex == 0 ? n - 1 : prevIndex - 1;

            for (size_t i = 1; i < n && unify::equal(points[nextIndex], item); ++i)
                nextIndex = unify::nextIndex(n, nextIndex);

            if (prevIndex == exteriorVertex || nextIndex == exteriorVertex)
                return true;

            const Vector p(item);

            const auto u = Vector(points[prevIndex]) - p;
            const auto v = Vector(points[nextIndex]) - p;

            return unify::pointInSector(p, u, v, Vector(bridgeEnd), Vector(normal));
        }

        // Used when no hole center can be seen from the exterior. Tests the vertices instead, because a
        // concave hole can have a visible vertex even when its center cannot be seen.
        // Returns the hole and fills in link with the best bridge, or returns invalidIndex if there is none.
        size_t findBridge(NeighborLink& link) const
        {
            for (size_t i = 0; i < points.size(); ++i)
            {
                if (points.isExcluded(i))
                    continue;

                const auto& p = points[i];

                auto centerIndex = invalidIndex;

                for (size_t j = 0; j < polygons.size(); ++j)
                {
                    const auto& polygon = polygons[j];

                    for (size_t k = 0; k < polygon.size(); ++k)
                    {
                        const auto& q = polygon[k];
                        const auto distance = unify::distance2(p, q);

                        if (centerIndex != invalidIndex && distance >= link.distance)
                            continue;

                        if (unify::equal(p, q) || !bridgeInsideExterior(i, q))
                            continue;

                        if (unify::lineIntersectPolygon(polygon, q, p, normal, true, false, false))
                            continue;

                        if (nearestVertexBetweenExteriorAndPolygonIntersectOtherPolygons(i, j, k))
                            continue;

                        centerIndex = j;
                        link = {distance, i, k};
                    }
                }

                if (centerIndex != invalidIndex)
                    return centerIndex;
            }

            return invalidIndex;
        }

        // Start a chain of holes at each exterior point that wins a hole.
        void createListOfCenters()
        {
            listOfCenters.clear();
            listOfCenters.resize(points.size());

            std::unordered_map<size_t, NeighborLink> nearestNeighbors;

            // Step 1: Each exterior point proposes the nearest hole it can see. Each hole keeps the closest proposal.
            for (size_t pointIndex = 0; pointIndex < points.size(); ++pointIndex)
            {
                const auto centerIndex = getNearestVisibleCenter(pointIndex);

                if (centerIndex == invalidIndex)
                    continue;

                const auto& polygon = polygons[centerIndex];
                const auto vertexIndex = unify::getClosestVertex(polygon, points[pointIndex], normal);

                if (vertexIndex == invalidIndex)
                    continue;

                if (!bridgeInsideExterior(pointIndex, polygon[vertexIndex]))
                    continue;

                const auto distance = unify::distance2(points[pointIndex], polygon[vertexIndex]);

                const auto neighbor = nearestNeighbors.find(centerIndex);

                if (neighbor != nearestNeighbors.end() && distance >= neighbor->second.distance)
                    continue;

                if (nearestVertexBetweenExteriorAndPolygonIntersectOtherPolygons(pointIndex, centerIndex, vertexIndex))
                    continue;

                nearestNeighbors[centerIndex] = {distance, pointIndex, vertexIndex};
            }

            if (nearestNeighbors.empty())
            {
                NeighborLink link{};
                const auto centerIndex = findBridge(link);

                if (centerIndex == invalidIndex)
                    return;

                nearestNeighbors[centerIndex] = link;
            }

            // Step 2: Connect each hole to its winning exterior point, unless the bridge crosses a chain already made.
            for (const auto& [centerIndex, link] : nearestNeighbors)
            {
                if (centers.isExcluded(centerIndex))
                    continue;

                const auto pointIndex = link.prev;
                const auto vertexIndex = link.next;

                if (points.isExcluded(pointIndex))
                    continue;

                if (lineIntersectListOfCenters(pointIndex, centerIndex, vertexIndex))
                    continue;

                auto& list = listOfCenters[pointIndex];

                const auto centerBegin = centers.append(points[pointIndex]);

                list.push_back(centerBegin);
                list.push_back(centerIndex);

                centers[centerBegin].next = pointIndex;
                centers[centerIndex].prev = vertexIndex;

                centers.exclude(centerBegin);
                centers.exclude(centerIndex);

                computeCenterNeighbors(centerIndex);
            }
        }

        // Add one more hole to each chain, and repeat until no hole can be added.
        void extendListOfCenters()
        {
            bool continueExtend(false);

            std::unordered_map<size_t, std::pair<size_t, NeighborLink>> nearestNeighbors;

            // Step 1: The end of each chain proposes the nearest hole it can see that is not connected yet.
            for (size_t indexOfList = 0; indexOfList < listOfCenters.size(); ++indexOfList)
            {
                if (points.isExcluded(indexOfList))
                    continue;

                const auto& list = listOfCenters[indexOfList];

                if (list.empty())
                    continue;

                const auto prevCenterIndex = list.back();

                const auto nextCenterIndex = getNearestNeighbor(centerNeighbors, prevCenterIndex);

                if (nextCenterIndex == invalidIndex)
                {
                    points.exclude(indexOfList); // This chain is finished.
                    continue;
                }

                const auto [prevVertexIndex, nextVertexIndex] =
                    unify::getClosestVertex(polygons[prevCenterIndex], polygons[nextCenterIndex], normal);

                if (prevVertexIndex == invalidIndex || nextVertexIndex == invalidIndex)
                    continue;

                continueExtend = true;

                const auto distance = unify::distance2(polygons[prevCenterIndex][prevVertexIndex],
                                                       polygons[nextCenterIndex][nextVertexIndex]);

                const auto it = nearestNeighbors.find(nextCenterIndex);

                if (it != nearestNeighbors.end())
                {
                    auto& neighbor = it->second;
                    auto& [_, link] = neighbor;

                    // Only replace if this candidate is closer.
                    if (distance >= link.distance)
                        continue;

                    if (nearestVertexBetweenPolygonsIntersectOtherPolygons(prevCenterIndex, prevVertexIndex,
                                                                           nextCenterIndex, nextVertexIndex))
                        continue;

                    neighbor = {indexOfList, {distance, prevVertexIndex, nextVertexIndex}};

                    continue;
                }

                if (nearestVertexBetweenPolygonsIntersectOtherPolygons(prevCenterIndex, prevVertexIndex,
                                                                       nextCenterIndex, nextVertexIndex))
                    continue;

                // First proposal for this hole.
                nearestNeighbors[nextCenterIndex] = {indexOfList, {distance, prevVertexIndex, nextVertexIndex}};
            }

            if (nearestNeighbors.empty())
            {
                if (continueExtend)
                    extendListOfCenters();

                return;
            }

            continueExtend = false;

            // Step 2: Add each hole to the chain that proposed it, unless the bridge crosses another chain.
            for (const auto& [nextCenterIndex, neighbor] : nearestNeighbors)
            {
                if (centers.isExcluded(nextCenterIndex))
                    continue;

                const auto& [indexOfList, link] = neighbor;

                if (points.isExcluded(indexOfList))
                    continue;

                auto& list = listOfCenters[indexOfList];

                const auto prevCenterIndex = list.back();

                if (lineIntersectListOfCenters(nextCenterIndex, link.next, prevCenterIndex, link.prev))
                    continue;

                continueExtend = true;

                auto& prevCenter = centers[prevCenterIndex];

                prevCenter.next = link.prev;

                // Add the hole to the chain and connect it to the bridge.
                list.push_back(nextCenterIndex);

                auto& nextCenter = centers[nextCenterIndex];

                nextCenter.prev = link.next;

                // The hole is connected, so it is no longer a target.
                centers.exclude(nextCenterIndex);

                computeCenterNeighbors(nextCenterIndex);
            }

            if (!continueExtend && neighborListIsEmpty(centerNeighbors))
                return;

            extendListOfCenters();
        }

        // Rotate the polygon so that the vertex where the bridge arrives (prev) comes first.
        static void makePolygonStartAtCenterPrev(std::vector<P>& polygon, Center<P>& center)
        {
            if (center.prev == 0)
                return;

            if (polygon.empty())
                return;

            const auto size = polygon.size();

            if (center.prev >= size)
                throw std::out_of_range("index out of range");

            const auto pos = static_cast<iteratorPosition>(center.prev);

            std::rotate(polygon.begin(), polygon.begin() + pos, polygon.end());

            if (center.next != invalidIndex)
                center.next = (center.next + size - center.prev) % size;

            center.prev = 0;
        }

        void prepareCenter(std::vector<P>& polygon, Center<P>& center)
        {
            if (polygon.empty())
                return;

            makePolygonStartAtCenterPrev(polygon, center);

            center.polygon.resize(polygon.size());

            const auto indexOffset = static_cast<uint32_t>(unifyPoints.size());

            for (auto& point : polygon)
                unifyPoints.emplace_back(point);

            std::iota(center.polygon.begin(), center.polygon.end(), indexOffset);

            polygon.clear();
        }

        void prepareCenters()
        {
            unifyPoints = points.data();

            for (const auto& list : listOfCenters)
            {
                if (list.empty())
                    continue;

                // The first entry of a chain stands for the exterior point where the chain starts.
                auto centerIndex = list[0];
                auto& startCenter = centers[centerIndex];

                startCenter.next = 0;
                startCenter.polygon.emplace_back(static_cast<uint32_t>(centerIndex));

                for (size_t index = 1; index < list.size(); index++)
                {
                    centerIndex = list[index];

                    prepareCenter(polygons[centerIndex], centers[centerIndex]);
                }
            }
        }

        void appendCenterPolygon(Center<P>& item, const iteratorPosition pos = 0)
        {
            const auto front = item.polygon.front();

            unifyPolygon.insert(unifyPolygon.end(), std::make_move_iterator(item.polygon.begin() + pos),
                                std::make_move_iterator(item.polygon.end()));

            unifyPolygon.emplace_back(front);

            item.polygon.clear();
        }

        void unifyPolygonForward(Center<P>& item, const Center<P>& next)
        {
            if (item.prev != 0)
                throw std::runtime_error("prev is not zero");

            if (item.next == invalidIndex)
                throw std::runtime_error("next is not defined");

            if (item.next + 1 > item.polygon.size())
                throw std::runtime_error("next out of range");

            // The next bridge leaves from a later vertex. Add the polygon up to that vertex.
            // The rest is added on the way back.
            if (item.next != 0)
            {
                const auto pos = static_cast<iteratorPosition>(item.next + 1);

                unifyPolygon.insert(unifyPolygon.end(), item.polygon.begin(), item.polygon.begin() + pos);
                return;
            }

            // The next bridge leaves from the first vertex, so the polygon is not split.
            // It can be added whole only if it fits in the sector between the bridge arriving (u) and the
            // bridge leaving (v).
            const auto& prevPoint = unifyPoints[unifyPolygon.back()];
            const auto& itemPoint = unifyPoints[item.polygon[item.next]];
            const auto& nextPoint = unifyPoints[next.polygon[next.prev]];

            const Vector p(itemPoint), direction(normal);

            const auto v = Vector(nextPoint) - p;
            const auto u = Vector(prevPoint) - p;

            const auto& headPoint = unifyPoints[item.polygon[1]];
            const auto& tailPoint = unifyPoints[item.polygon.back()];

            // The second and the last vertex are the two neighbors of the first, so they are enough to test.
            if (unify::pointInSector(p, u, v, Vector(headPoint), direction) &&
                unify::pointInSector(p, u, v, Vector(tailPoint), direction))
            {
                // Mark the polygon as added whole, so that the backward pass has nothing more to add.
                item.next = item.prev = item.polygon.front();

                appendCenterPolygon(item);
            }
            else
            {
                // Add only the first vertex now. The backward pass adds the rest of the polygon.
                unifyPolygon.emplace_back(item.polygon.front());
            }
        }

        void unifyPolygonBackward(Center<P>& item)
        {
            // The polygon was added whole on the way forward. Add its first vertex again to close it.
            if (item.polygon.empty() && item.next == item.prev)
            {
                unifyPolygon.emplace_back(static_cast<uint32_t>(item.next));
                return;
            }

            // Add the rest of the polygon, from the vertex where the bridge leaves to the end.
            if (item.next != 0)
            {
                appendCenterPolygon(item, static_cast<iteratorPosition>(item.next));
                return;
            }

            // The bridge leaves from the first vertex. Add the whole polygon.
            if (!item.polygon.empty())
            {
                appendCenterPolygon(item);
                return;
            }

            throw std::runtime_error("Empty polygon");
        }

        // Walk one chain of holes forward, and then back along the other side of each bridge.
        void unifyPolygons(const size_t listOfCentersIndex)
        {
            unifyPolygon.emplace_back(static_cast<uint32_t>(listOfCentersIndex));

            const auto& list = listOfCenters[listOfCentersIndex];

            if (list.size() < 2)
                return;

            for (size_t index = 1; index < list.size() - 1; ++index)
            {
                const auto centerItemIndex = list[index];
                const auto centerNextIndex = list[index + 1];

                auto& centerItem = centers[centerItemIndex];
                auto& centerNext = centers[centerNextIndex];

                unifyPolygonForward(centerItem, centerNext);
            }

            {
                const size_t index = list.size() - 1;

                const auto centerItemIndex = list[index];

                auto& centerItem = centers[centerItemIndex];

                appendCenterPolygon(centerItem);
            }

            for (size_t index = list.size() - 2; index > 0; --index)
            {
                const auto centerItemIndex = list[index];

                auto& centerItem = centers[centerItemIndex];

                unifyPolygonBackward(centerItem);
            }

            unifyPolygon.emplace_back(static_cast<uint32_t>(listOfCentersIndex));
        }

        void unifyPolygons()
        {
            for (size_t listOfCentersIndex = 0; listOfCentersIndex < listOfCenters.size(); ++listOfCentersIndex)
                unifyPolygons(listOfCentersIndex);
        }

        std::vector<std::vector<size_t>> centerNeighbors;

      public:
        P normal;
        bool unifiedPolygon;

        Points<P> points;
        Points<Center<P>> centers;

        std::vector<std::vector<P>> polygons;
        std::vector<std::vector<size_t>> listOfCenters;

        std::vector<P> unifyPoints;
        std::vector<uint32_t> unifyPolygon;
    };

    template <typename P = Point>
    std::pair<std::vector<uint32_t>, std::vector<P>> unifyContours(PolygonContours<P>& contours)
    {
        if (contours.empty())
        {
            // TODO: is it necessary to return the points? Could they be const?
            return {contours.unifyPolygon, contours.unifyPoints};
        }

        const auto count = contours.polygons.size();

        // Only the first pass may change the winding of a hole.
        PolygonContours<P> rest(contours, false);

        // A round that connects no hole will not connect one in the next round either. The holes
        // that are left cannot be reached, for example a hole without area, and are left out.

        if (rest.polygons.size() >= count)
            return {rest.unifyPolygon, rest.unifyPoints};

        return unifyContours(rest);
    }

    //-------------------------------------------------------------------------------------------------------

    // Entry points for unifying a polygon with its holes.
    //
    // unifyContours consumes the input contours and returns the vertex indices and points.
    // unify preserves the input contours and returns the points in traversal order.
    //
    // Both functions default to checkWindings = true and reverse any hole that runs in the same
    // direction as the exterior. Pass false if all holes already run the opposite way.
    template <typename P = Point>
    std::pair<std::vector<uint32_t>, std::vector<P>> unifyContours(std::vector<P>& exteriorPolygon,
                                                                   std::vector<std::vector<P>>& interiorPolygons,
                                                                   const P& normal, bool checkWindings = true)
    {
        PolygonContours<P> contours(exteriorPolygon, interiorPolygons, normal, checkWindings);

        return unifyContours(contours);
    }

    template <typename P = Point>
    std::pair<std::vector<uint32_t>, std::vector<P>> unifyContours(std::vector<P>& exterior,
                                                                   std::vector<std::vector<P>>& interior,
                                                                   bool checkWindings = true)
    {
        PolygonContours<P> contours(exterior, interior, checkWindings);

        return unifyContours(contours);
    }

    // Main entry point. Returns the vertices of one polygon in traversal order and leaves both inputs unchanged.
    // Each bridge is walked in both directions, so its endpoints are repeated in the result.
    // With checkWindings enabled (default), holes run opposite to the exterior.
    template <typename P = Point>
    std::vector<P> unify(const std::vector<P>& exterior, const std::vector<std::vector<P>>& interior,
                         bool checkWindings = true)
    {
        auto copyExterior(exterior);
        auto copyInterior(interior);

        const auto [polygon, points] = unify::unifyContours(copyExterior, copyInterior, checkWindings);

        std::vector<P> unified;

        unified.reserve(polygon.size());

        for (const auto index : polygon)
            unified.emplace_back(points[index]);

        return unified;
    }
}

#endif // UNIFY_POLYGON
