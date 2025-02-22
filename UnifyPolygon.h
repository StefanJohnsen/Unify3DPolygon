#pragma once
/*
  UnifyPolygon.h

  C++ Template Class for unify 3D polygon with holes

  Copyright (c) 2025 FalconCoding

  Author: Stefan Falk Johnsen
  Email: stefan.johnsen@outlook.com

  This software is released under the MIT License.
 */

 // DENNE SKAL UT I ET REPO. SAMME SOM triangulate FREE FUNCTION


#include <vector>
#include <cstddef>
#include <iostream>
#include <algorithm>
#include <unordered_set>

namespace unify
{
	static constexpr float epsilon = 1e-6f;

	struct Point
	{
		Point() : x(0.0f), y(0.0f), z(0.0f) {}
		Point(const float& x, const float& y, const float& z) : x(x), y(y), z(z) {}
		float x;
		float y;
		float z;
	};

	inline bool equal(const double& a, const double& b, const float& eps)
	{
		return std::fabs(a - b) <= eps;
	}

	inline bool equal(const float& a, const float& b, const float& eps)
	{
		return std::fabsf(a - b) <= eps;
	}

	inline bool equal(const double& a, const double& b)
	{
		return unify::equal(a, b, epsilon);
	}

	inline bool equal(const float& a, const float& b)
	{
		return unify::equal(a, b, epsilon);
	}

	inline bool zero(const double& f)
	{
		return unify::equal(f, 0);
	}

	inline bool zero(const float& f)
	{
		return unify::equal(f, 0.f);
	}

	inline bool unit(const double& f)
	{
		return unify::equal(f, 1);
	}

	inline bool unit(const float& f)
	{
		return unify::equal(f, 1.f);
	}

	inline double magnitude(const double& x, const double& y, const double& z)
	{
		return sqrt(x * x + y * y + z * z);
	}

	inline float magnitude(const float& x, const float& y, const float& z)
	{
		return sqrt(x * x + y * y + z * z);
	}

	inline double magnitude2(const double& x, const double& y, const double& z)
	{
		return x * x + y * y + z * z;
	}

	inline float magnitude2(const float& x, const float& y, const float& z)
	{
		return x * x + y * y + z * z;
	}

	template <typename T = Point>
	bool equal(const T& p, const T& q, const float& eps)
	{
		if (!unify::equal(p.x, q.x, eps)) return false;
		if (!unify::equal(p.y, q.y, eps)) return false;
		if (!unify::equal(p.z, q.z, eps)) return false;

		return true;
	}

	template <typename T = Point>
	bool equal(const T& p, const T& q)
	{
		if (!unify::equal(p.x, q.x)) return false;
		if (!unify::equal(p.y, q.y)) return false;
		if (!unify::equal(p.z, q.z)) return false;

		return true;
	}

	template <typename T = Point>
	bool zero(const T& p)
	{
		if (!unify::zero(p.x)) return false;
		if (!unify::zero(p.y)) return false;
		if (!unify::zero(p.z)) return false;

		return true;
	}

	template <typename T = Point>
	bool zero(const T& p, const float& tolerance)
	{
		if (!unify::equal(p.x, 0.0f, tolerance)) return false;
		if (!unify::equal(p.y, 0.0f, tolerance)) return false;
		if (!unify::equal(p.z, 0.0f, tolerance)) return false;

		return true;
	}

	template <typename T = Point>
	void nan(T& p)
	{
		p.x = p.y = p.z = NAN;
	}

	template <typename T = Point>
	bool isnan(const T& p)
	{
		if (!std::isnan(p.x)) return false;
		if (!std::isnan(p.y)) return false;
		if (!std::isnan(p.z)) return false;

		return true;
	}

	template <typename T = Point>
	void removeNan(std::vector<T>& polygon)
	{
		polygon.erase(std::remove_if(polygon.begin(), polygon.end(), isnan<T>), polygon.end());
	}

	template <typename T>
	T add(const T& p, const T& q)
	{
		return { p.x + q.x, p.y + q.y, p.z + q.z };
	}

	template <typename T>
	T subtract(const T& p, const T& q)
	{
		return { p.x - q.x, p.y - q.y, p.z - q.z };
	}

	template <typename T>
	T multiply(const T& v, float factor)
	{
		return { v.x * factor, v.y * factor, v.z * factor };
	}

	template <typename T>
	T divide(const T& v, float factor)
	{
		if (unify::zero(factor))
			throw std::runtime_error("Division by zero is not allowed.");

		return { v.x / factor, v.y / factor, v.z / factor };
	}

	template <typename T = Point>
	float magnitude(const T& u)
	{
		return unify::magnitude(u.x, u.y, u.z);
	}

	template <typename T = Point>
	float magnitude2(const T& u)
	{
		return unify::magnitude2(u.x, u.y, u.z);
	}

	template <typename T = Point>
	float distance(const T& p, const T& q)
	{
		return unify::magnitude(unify::subtract(p, q));
	}

	template <typename T = Point>
	float distance2(const T& p, const T& q)
	{
		return unify::magnitude2(unify::subtract(p, q));
	}

	template <typename T = Point>
	T normalize(const T& p)
	{
		const auto m = unify::magnitude(p);

		if (m == 0.) return {};

		return { p.x / m, p.y / m, p.z / m };
	}

	template <typename T = Point>
	double dot(const T& u, const T& v)
	{
		static double dx, dy, dz;

		dx = static_cast<double>(u.x) * static_cast<double>(v.x);
		dy = static_cast<double>(u.y) * static_cast<double>(v.y);
		dz = static_cast<double>(u.z) * static_cast<double>(v.z);

		return dx + dy + dz;
	}

	template <typename T = Point>
	T cross(const T& u, const T& v)
	{
		return { u.y * v.z - u.z * v.y, u.z * v.x - u.x * v.z, u.x * v.y - u.y * v.x };
	}

	enum class TurnDirection : int8_t
	{
		Right = 1,
		Left = -1,
		NoTurn = 0
	};

	template <typename T = Point>
	TurnDirection turn(const T& p, const T& u, const T& n, const T& q)
	{
		static T v;
		static double dot;

		v = unify::subtract(q, p);

		dot = unify::dot(unify::cross(v, u), n);

		if (dot > +epsilon) return TurnDirection::Right;
		if (dot < -epsilon) return TurnDirection::Left;

		return TurnDirection::NoTurn;
	}

	template <typename T = Point>
	TurnDirection turn(const T& p, const T& u, const T& n, const std::vector<T>& points)
	{
		static TurnDirection turn;

		if (points.empty())
			return TurnDirection::NoTurn;

		turn = unify::turn(p, u, n, points.front());

		for (const auto& point : points)
		{
			if (turn != unify::turn(p, u, n, point))
				return TurnDirection::NoTurn;
		}

		return turn;
	}

	template <typename T = Point>
	size_t sizePolygon(const std::vector<T>& polygon)
	{
		const auto n = polygon.size();

		if (n < 2) return 0;

		return unify::equal(polygon.front(), polygon.back()) ? n - 1 : n;
	}

	template <typename T = Point>
	T normalPolygon(const std::vector<T>& polygon) //Newel's method
	{
		T normal = T();

		const auto n = sizePolygon(polygon);

		if (n < 3) return {};

		for (size_t i = 0; i < n; i++)
		{
			const auto& item = polygon[i];
			const auto& next = polygon[(i + 1) % n];

			normal.x += (next.y - item.y) * (next.z + item.z);
			normal.y += (next.z - item.z) * (next.x + item.x);
			normal.z += (next.x - item.x) * (next.y + item.y);
		}

		return unify::normalize(normal);
	}

	//-------------------------------------------------------------------------------------------------------

	template <typename T = Point>
	bool clockwise(const T& normal, const T& camera)
	{
		auto clockwise(true);

		// Determine the dominant axis
		T absNormal = { std::abs(normal.x), std::abs(normal.y), std::abs(normal.z) };

		if (absNormal.x > absNormal.y && absNormal.x > absNormal.z)
			clockwise = normal.x < 0 ? camera.x >= 0 : camera.x < 0;
		else if (absNormal.y > absNormal.z)
			clockwise = normal.y < 0 ? camera.y >= 0 : camera.y < 0;
		else
			clockwise = normal.z < 0 ? camera.z >= 0 : camera.z < 0;

		return clockwise;
	}

	template <typename T = Point>
	void makeClockwise(std::vector<T>& polygon, const T& normal)
	{
		const auto camera = unify::multiply(normal, -1.f);
		if (unify::clockwise(normal, camera)) return;
		polygon = { polygon.rbegin(), polygon.rend() };
	}

	template <typename T = Point>
	void makeCounterClockwise(std::vector<T>& polygon, const T& normal)
	{
		const auto camera = unify::multiply(normal, -1.f);
		if (!unify::clockwise(normal, camera)) return;
		polygon = { polygon.rbegin(), polygon.rend() };
	}

	//-------------------------------------------------------------------------------------------------------
	// Internal helper struct for unifying polygon with interior holes
	//-------------------------------------------------------------------------------------------------------

	template <typename P = Point>
	struct PolygonContours
	{
		PolygonContours(std::vector<P>&& exterior, std::vector<std::vector<P>>&& interior, const P normal) : normal(std::move(normal)), exterior(std::move(exterior)), interior(std::move(interior))
		{
			if (this->exterior.empty())
				throw std::runtime_error("Empty exterior polygon");
			if (this->interior.empty())
				throw std::runtime_error("Empty interior polygon");
		}

		PolygonContours(const PolygonContours&) = delete;
		PolygonContours(PolygonContours&&) = delete;
		PolygonContours& operator=(const PolygonContours&) = delete;
		PolygonContours& operator=(PolygonContours&&) = delete;

		const P normal;
		std::vector<P> exterior;
		std::vector<std::vector<P>> interior;
	};

	struct PolygonContourConnect
	{
		size_t index = SIZE_MAX;
		size_t interiorVertex = SIZE_MAX;
		size_t exteriorVertex = SIZE_MAX;

		bool found() const { return index != SIZE_MAX; }
	};

	//-------------------------------------------------------------------------------------------------------

	//https://paulbourke.net/geometry/pointlineplane/lineline.c
	template <typename T = Point>
	bool lineIntersect(const T& P1, const T& V1, const T& P2, const T& V2, double& mu1, double& mu2)
	{
		mu1 = mu2 = 0.0;

		if (unify::zero(V1) || unify::zero(V2))
			return false;

		T v3 = { P1.x - P2.x, P1.y - P2.y, P1.z - P2.z };

		if (unify::zero(v3))
			return true;

		const auto d1343 = unify::dot(v3, V2);
		const auto d4321 = unify::dot(V2, V1);
		const auto d1321 = unify::dot(v3, V1);
		const auto d4343 = unify::dot(V2, V2);
		const auto d2121 = unify::dot(V1, V1);

		const auto denom = d2121 * d4343 - d4321 * d4321;

		if (denom == 0.0f) return false; //Diverge from Paul Bourke

		const auto numer = d1343 * d4321 - d1321 * d4343;

		mu1 = numer / denom;
		mu2 = (d1343 + d4321 * (mu1)) / d4343;

		return true;
	}

	template <typename T>
	bool pointOnLine(const T& Q, const T& L1, const T& L2)
	{
		const auto v = unify::subtract(Q, L1);
		const auto u = unify::subtract(L2, L1);

		const auto c = unify::cross(u, v);

		if (unify::magnitude(c) > epsilon) return false;

		const auto dot = unify::dot(v, u);
		const auto length = unify::dot(u, u);

		return dot >= 0 && dot <= length;
	}

	template <typename T>
	bool lineOnLine(const T& l1, const T& l2, const T& L1, const T& L2)
	{
		if (unify::pointOnLine(l1, L1, L2)) return true;
		if (unify::pointOnLine(l2, L1, L2)) return true;
		if (unify::pointOnLine(L1, l1, l2)) return true;
		if (unify::pointOnLine(L2, l1, l2)) return true;

		return false;
	}

	template <typename P = Point>
	bool lineIntersectPolygon(const std::vector<P>& polygon, const P& normal, const P& l1, const P& l2, bool testPolygonTurn)
	{
		double muL(0.0), muP(0.0);

		const auto u = unify::subtract(l2, l1);

		if (testPolygonTurn)
		{
			const auto turn = unify::turn<P>(l1, u, normal, polygon);

			if (turn != TurnDirection::NoTurn)  // All points is on the same side of the line
				return false;
		}

		const auto n = sizePolygon(polygon);

		for (size_t i = 0; i < n; i++)
		{
			const auto& s1 = polygon[i % n];
			const auto& s2 = polygon[(i + 1) % n];

			if (unify::equal(l1, s1)) continue;
			if (unify::equal(l1, s2)) continue;
			if (unify::equal(l2, s1)) continue;
			if (unify::equal(l2, s2)) continue;

			// Check if both points are on the same side of the line
			// If they are, the line segments do not intersect
			if (unify::turn(l1, u, normal, s1) == unify::turn(l1, u, normal, s2))
				continue;

			const auto v = unify::subtract(s2, s1);

			if (unify::lineIntersect(l1, u, s1, v, muL, muP))
			{
				if (zero(muL)) muL = 0.0;
				if (unit(muL)) muL = 1.0;
				if (zero(muP)) muP = 0.0;
				if (unit(muP)) muP = 1.0;

				if (muL >= 0.0 && muL <= 1.0 && muP >= 0.0 && muP <= 1.0)
					return true;
			}
			else
			{
				if (unify::lineOnLine(l1, l2, s1, s2))
					return true;
			}
		}

		return false;
	}

	template <typename P = Point>
	bool lineIntersectPolygon(const std::vector<std::vector<P>>& polygons, const P& normal, const P& l1, const P& l2, bool testPolygonTurn)
	{
		for (const auto& polygon : polygons)
		{
			if (lineIntersectPolygon(polygon, l1, l2, normal, testPolygonTurn))
				return true;
		}

		return false;
	}

	template <typename P = Point>
	bool polygonIntersectPolygon(const std::vector<P>& a, const std::vector<P>& b, const P& normal)
	{
		const auto n = sizePolygon(b);

		for (size_t index = 0; index < n; index++)
		{
			const auto& l1 = b[index % n];
			const auto& l2 = b[(index + 1) % n];

			if (equal(l1, l2))
				continue;
			if (lineIntersectPolygon(a, normal, l1, l2, false))
				return true;
		}

		return false;
	}

	template <typename P = Point>
	bool doPolygonsIntersect(const std::vector<std::vector<P>>& polygons, const P& normal)
	{
		const auto n = polygons.size();

		for (size_t i = 0; i < n; ++i)
		{
			for (size_t j = i + 1; j < n; ++j)
			{
				if (polygonIntersectPolygon(polygons[i], polygons[j], normal))
					return true;
			}
		}

		return false;
	}

	template <typename T = Point>
	void removeConsecutiveEqualItems(std::vector<T>& polygon)
	{
		if (polygon.size() < 2) return;

		auto new_end = std::unique(polygon.begin(), polygon.end(),
			[](const T& a, const T& b) { return unify::equal<T>(a, b); });

		polygon.erase(new_end, polygon.end());

		if (polygon.size() < 2) return;

		if (unify::equal<T>(polygon.back(), polygon.front()))
			polygon.pop_back();
	}

	template <typename P>
	void removeInvalidInterior(std::vector<std::vector<P>>& polygons)
	{
		auto new_end = std::remove_if(polygons.begin(), polygons.end(),
			[](const std::vector<P>& poly) { return poly.size() < 3; });

		polygons.erase(new_end, polygons.end());
	}

	template <typename P = Point, typename T = float>
	struct Hasher
	{
		std::size_t operator()(const P& p) const { return make(p); }

		static std::size_t make(const P& p)
		{
			const auto h0 = std::hash<T>{}(p.x);
			const auto h1 = std::hash<T>{}(p.y);
			const auto h2 = std::hash<T>{}(p.z);

			return (h0) ^ (h1 << 1) ^ (h2 << 2);
		}

		bool operator()(const P& a, const P& b) const
		{
			return unify::equal(a, b);
		}
	};

	template <typename P = Point>
	std::unordered_set<P, Hasher<P>, Hasher<P>> getHubList(const std::vector<P>& polygon)
	{
		std::unordered_set<P, Hasher<P>, Hasher<P>> hubs;

		const auto n = polygon.size();

		if (n < 2) return {};

		for (size_t i = 0; i < n - 1; ++i)
		{
			for (size_t j = i + 1; j < n; ++j)
			{
				if (unify::equal(polygon[i], polygon[j]))
				{
					hubs.insert(polygon[i]);
					break;
				}
			}
		}

		return std::move(hubs);
	}

	template <typename P = Point>
	std::pair<size_t, size_t> getIndexHub(const std::vector<P>& polygon, const P& hub)
	{
		std::pair index(SIZE_MAX, SIZE_MAX);

		const auto n = polygon.size();

		if (n < 2) return {};

		for (size_t i = 0; i < n; ++i)
		{
			if (unify::equal(hub, polygon[i]))
			{
				if (index.first == SIZE_MAX)
					index.first = i;
				else
				{
					index.second = i;
					return index;
				}
			}
		}

		return { SIZE_MAX, SIZE_MAX };
	}

	template <typename P = Point>
	bool getConnectedIndexHub(const std::vector<P>& polygon, const P& hub, std::pair<size_t, size_t>& hubA, std::pair<size_t, size_t>& hubB)
	{
		const auto n = polygon.size();

		if (n < 2) return {};

		auto indexHub = unify::getIndexHub(polygon, hub);

		if (indexHub.first == SIZE_MAX || indexHub.second == SIZE_MAX)
			return false;

		auto index = indexHub.first;
		const auto prevIndex1 = (index - 1 + n) % n;
		const auto itemIndex1 = index % n;
		const auto nextIndex1 = (index + 1) % n;

		index = indexHub.second;
		const auto prevIndex2 = (index - 1 + n) % n;
		const auto itemIndex2 = index % n;
		const auto nextIndex2 = (index + 1) % n;

		if (unify::equal(polygon[nextIndex1], polygon[prevIndex2]))
		{
			hubA = { itemIndex1, nextIndex1 };
			hubB = { prevIndex2, itemIndex2 };
		}
		else if (unify::equal(polygon[prevIndex1], polygon[nextIndex2]))
		{
			hubA = { prevIndex1, itemIndex1 };
			hubB = { itemIndex2, nextIndex2 };
		}
		else
			return false;

		return true;
	}

	template<typename P = Point>
	std::pair<std::vector<P>, std::vector<P>> removeConnectedHub(const std::vector<P>& polygon, const std::pair<size_t, size_t>& hubA, const std::pair<size_t, size_t>& hubB)
	{
		const auto n = sizePolygon(polygon);

		if (n <= 3)  return { {},{} };

		std::vector<P> polygonA;
		std::vector<P> polygonB;

		polygonA = polygon;

		polygonB.reserve(polygon.size());

		auto start = hubA.second;

		for (size_t i = start; i < polygonA.size(); i++)
		{
			const auto index = i % n;

			if (index == hubB.first)
				break;

			polygonB.emplace_back(polygonA[index]);
			nan(polygonA[index]);
		}

		nan(polygonA[hubB.first]);
		nan(polygonA[hubB.second]);

		removeNan(polygonA);

		return { std::move(polygonA), std::move(polygonB) };
	}

	//-------------------------------------------------------------------------------------------------------

	template <typename P = Point>
	void unifyContoursToExterior(std::vector<PolygonContourConnect>& collect, PolygonContours<P>& contours)
	{
		const auto& exterior = contours.exterior; // Keep original exterior as a reference
		std::vector<P> newExterior;                   // Build a new exterior polygon

		size_t previousExteriorVertex = 0; // Track the previous exterior vertex to preserve order

		if (exterior.empty())
			return;

		std::sort(collect.begin(), collect.end(), [](const PolygonContourConnect& a, const PolygonContourConnect& b) {
			return a.exteriorVertex < b.exteriorVertex;
			});

		for (const auto& contour : collect)
		{
			// Ensure the contour is valid before proceeding
			if (!contour.found())
				continue;

			auto& interior = contours.interior[contour.index]; // Interior polygon to merge

			if (interior.empty())
				continue;

			// Rotate the interior polygon to start at the specified vertex
			if (contour.interiorVertex != 0)
			{
				auto it = std::next(interior.begin(), contour.interiorVertex);
				std::rotate(interior.begin(), it, interior.end());
			}

			// Close the loop for the interior polygon
			if (!unify::equal(interior.back(), interior.front()))
				interior.emplace_back(interior.front());

			// Copy the portion of the exterior polygon up to the current exterior vertex
			newExterior.insert(newExterior.end(), std::next(exterior.begin(), previousExteriorVertex), std::next(exterior.begin(), contour.exteriorVertex));

			// Append the entire interior polygon into the new exterior
			newExterior.insert(newExterior.end(), std::make_move_iterator(interior.begin()), std::make_move_iterator(interior.end()));

			// Explicitly clear the interior polygon after moving (invalid state)
			interior.clear();

			// Update the previous exterior vertex
			previousExteriorVertex = contour.exteriorVertex;
		}

		// Append the remaining portion of the exterior polygon
		newExterior.insert(newExterior.end(), std::next(exterior.begin(), previousExteriorVertex), exterior.end());

		// Close the loop of the new exterior polygon
		if (!unify::equal(newExterior.back(), newExterior.front()))
			newExterior.emplace_back(newExterior.front());

		// Remove any empty interior polygons
		contours.interior.erase(
			std::remove_if(contours.interior.begin(), contours.interior.end(), [](const auto& poly) { return poly.empty(); }),
			contours.interior.end());

		// Update the contours with the newly constructed exterior
		contours.exterior = std::move(newExterior);
	}

	//-------------------------------------------------------------------------------------------------------

	template <typename P = Point>
	void unifyContourToExterior(std::vector<P>& exterior, size_t exteriorVertex, std::vector<P>& interior, size_t interiorVertex)
	{
		if (exteriorVertex != 0)
		{
			auto it = std::next(exterior.begin(), exteriorVertex);
			std::rotate(exterior.begin(), it, exterior.end());
		}

		if (interiorVertex != 0)
		{
			auto it = std::next(interior.begin(), interiorVertex);
			std::rotate(interior.begin(), it, interior.end());
		}

		exterior.emplace_back(exterior.front());
		interior.emplace_back(interior.front());

		exterior.insert(exterior.begin(), std::make_move_iterator(interior.begin()), std::make_move_iterator(interior.end()));
	}

	//Exterior is clockwise oriented, interior is counter clockwise
	template <typename P = Point>
	void unifyContourToExterior(const PolygonContourConnect& connect, PolygonContours<P>& contours)
	{
		unify::unifyContourToExterior(contours.exterior, connect.exteriorVertex, contours.interior[connect.index], connect.interiorVertex);

		contours.interior.erase(contours.interior.begin() + connect.index);
	}

	template <typename P = Point>
	bool canUnifyContoursToExterior(const std::vector<P>& exterior, size_t exteriorVertex, const std::vector<P>& interior, size_t interiorVertex, const P& normal)
	{
		const auto n = exterior.size();

		if (n < 2) return false;

		const auto& i = exteriorVertex;

		const auto& exterior_prev = exterior[(i - 1 + n) % n];
		const auto& exterior_item = exterior[i % n];
		const auto& exterior_next = exterior[(i + 1) % n];

		auto v = unify::subtract(exterior_next, exterior_item);
		auto u = unify::subtract(exterior_item, exterior_prev);

		const auto& inside_item = interior[interiorVertex];

		if (unify::turn<P>(exterior_item, u, normal, exterior_next) == TurnDirection::Right)
		{
			// Item is Convex vertex

			if (unify::turn<P>(exterior_item, u, normal, inside_item) == TurnDirection::Left)
				return false;

			if (unify::turn<P>(exterior_item, v, normal, inside_item) == TurnDirection::Left)
				return false;

			return true;
		}
		else
		{
			// Item is Concave vertex

			if (unify::turn<P>(exterior_item, u, normal, inside_item) == TurnDirection::Right)
				return true;

			if (unify::turn<P>(exterior_item, v, normal, inside_item) == TurnDirection::Right)
				return true;

			return false;
		}
	}

	template <typename P = Point>
	bool canUnifyContoursToExterior(const PolygonContourConnect& connect, const PolygonContours<P>& contours)
	{
		return unify::canUnifyContoursToExterior(contours.exterior, connect.exteriorVertex, contours.interior[connect.index], connect.interiorVertex, contours.normal);
	}

	template <typename P = Point>
	void storeConnectedPoints(std::unordered_set<P, Hasher<P>, Hasher<P>>& hubs, const std::vector<P>& exterior, size_t exteriorVertex, const std::vector<P>& interior, size_t interiorVertex)
	{
		hubs.insert(exterior[exteriorVertex]);
		hubs.insert(interior[interiorVertex]);
	}

	template <typename P = Point>
	void storeConnectedPoints(std::unordered_set<P, Hasher<P>, Hasher<P>>& hubs, const PolygonContourConnect& connect, const PolygonContours<P>& contours)
	{
		unify::storeConnectedPoints(hubs, contours.exterior, connect.exteriorVertex, contours.interior[connect.index], connect.interiorVertex);
	}

	template <typename P = Point>
	PolygonContourConnect getClosestContourWithoutIntersectionOriginal(const std::vector<P>& exterior_polygon, const std::vector<std::vector<P>>& interior_polygons, const P& normal, const std::unordered_set<P, Hasher<P>, Hasher<P>>& exclude)
	{
		float minDistance(FLT_MAX);

		PolygonContourConnect connect;

		auto isExcluded = [&](const P& point) { return exclude.contains(point); };

		for (size_t i = 0; i < interior_polygons.size(); ++i)
		{
			const auto& interior_polygon = interior_polygons[i];

			for (size_t j = 0; j < interior_polygon.size(); ++j)
			{
				const auto& interior_point = interior_polygon[j];

				if (isExcluded(interior_point)) continue;

				for (size_t n = 0; n < exterior_polygon.size(); ++n)
				{
					const auto& exterior_point = exterior_polygon[n];

					if (isExcluded(exterior_point)) continue;

					const auto dist = distance2(interior_point, exterior_point);

					if (dist >= minDistance)
						continue;
					if (lineIntersectPolygon<P>(exterior_polygon, normal, interior_point, exterior_point, false))
						continue;
					if (lineIntersectPolygon<P>(interior_polygons, normal, interior_point, exterior_point, true))
						continue;

					connect.index = i;
					connect.interiorVertex = j;
					connect.exteriorVertex = n;

					minDistance = dist;

					if (zero(dist)) return connect;
				}
			}
		}

		return connect;
	}

	template <typename P = Point>
	PolygonContourConnect getClosestContourWithoutIntersection(const std::vector<P>& exterior_polygon, const std::vector<std::vector<P>>& interior_polygons, const P& normal, const std::unordered_set<P, Hasher<P>, Hasher<P>>& exclude)
	{
		using ConnectionWithDistance = std::pair<float, PolygonContourConnect>;

		// Calculate the total number of potential connections
		size_t totalConnections = 0;
		for (const auto& interior_polygon : interior_polygons)
			totalConnections += interior_polygon.size() * exterior_polygon.size();

		// Static list for storing distances and connections
		static std::vector<ConnectionWithDistance> distanceList;

		// Resize only if needed
		if (totalConnections > distanceList.size()) {
			distanceList.resize(totalConnections); // Preallocate to maximum potential size
		}

		auto isExcluded = [&](const P& point) { return exclude.contains(point); };

		// Populate the list directly
		size_t index = 0;
		for (size_t i = 0; i < interior_polygons.size(); ++i) {
			const auto& interior_polygon = interior_polygons[i];

			for (size_t j = 0; j < interior_polygon.size(); ++j) {
				const auto& interior_point = interior_polygon[j];

				if (isExcluded(interior_point)) continue;

				for (size_t n = 0; n < exterior_polygon.size(); ++n) {
					const auto& exterior_point = exterior_polygon[n];

					if (isExcluded(exterior_point)) continue;

					auto& connect = distanceList[index++];

					connect.first = distance2(interior_point, exterior_point);
					connect.second.index = i;
					connect.second.interiorVertex = j;
					connect.second.exteriorVertex = n;
				}
			}
		}

		// Sort only the valid portion of the list
		std::sort(distanceList.begin(), distanceList.begin() + index,
			[](const ConnectionWithDistance& a, const ConnectionWithDistance& b) {
				return a.first < b.first;
			});

		// Iterate over the sorted list and test for intersections
		for (size_t i = 0; i < index; ++i) {
			const auto& [dist, connect] = distanceList[i];
			const auto& interior_point = interior_polygons[connect.index][connect.interiorVertex];
			const auto& exterior_point = exterior_polygon[connect.exteriorVertex];

			if (!lineIntersectPolygon(exterior_polygon, normal, interior_point, exterior_point, false) &&
				!lineIntersectPolygon(interior_polygons, normal, interior_point, exterior_point, true)) {
				return connect; // Return the first valid connection
			}
		}

		return {}; // Return empty connection if no valid connection is found
	}

	template <typename P = Point>
	std::vector<PolygonContourConnect> collectContoursWithoutIntersection(const std::vector<P>& exterior_polygon, const std::vector<std::vector<P>>& interior_polygons, const P& normal, const std::unordered_set<P, Hasher<P>, Hasher<P>>& exclude)
	{
		// Map to store the closest contour for each exterior vertex
		std::unordered_map<size_t, std::pair<PolygonContourConnect, float>> closestContours;

		auto isExcluded = [&](const P& point) { return exclude.contains(point); };

		// Iterate through interior polygons
		for (size_t interiorIdx = 0; interiorIdx < interior_polygons.size(); ++interiorIdx)
		{
			const auto& interior_polygon = interior_polygons[interiorIdx];

			// Iterate through vertices of the current interior polygon
			for (size_t interiorVertexIdx = 0; interiorVertexIdx < interior_polygon.size(); ++interiorVertexIdx)
			{
				const auto& interior_point = interior_polygon[interiorVertexIdx];

				if (isExcluded(interior_point)) continue;

				// Iterate through vertices of the exterior polygon
				for (size_t exteriorVertexIdx = 0; exteriorVertexIdx < exterior_polygon.size(); ++exteriorVertexIdx)
				{
					const auto& exterior_point = exterior_polygon[exteriorVertexIdx];

					if (isExcluded(exterior_point)) continue;

					// Check for intersections
					if (lineIntersectPolygon<P>(exterior_polygon, normal, interior_point, exterior_point))
						continue;
					if (lineIntersectPolygon<P>(interior_polygons, normal, interior_point, exterior_point, true))
						continue;

					// Compute squared distance
					float distance = distance2(interior_point, exterior_point);

					// Keep only the closest contour for this exterior vertex
					if (!closestContours.contains(exteriorVertexIdx) || distance < closestContours[exteriorVertexIdx].second)
						closestContours[exteriorVertexIdx] = { { interiorIdx, interiorVertexIdx, exteriorVertexIdx }, distance };
				}
			}
		}
		// Post-process closestContours to remove duplicate interior polygons
		std::unordered_map<size_t, std::pair<PolygonContourConnect, float>> uniqueClosestContours; // Track unique interior polygons and their distances

		for (const auto& [contour, distance] : closestContours | std::views::values)
		{
			if (!uniqueClosestContours.contains(contour.index) || distance < uniqueClosestContours[contour.index].second)
				uniqueClosestContours[contour.index] = { contour, distance };
		}

		// Collect all closest contours into a vector
		std::vector<PolygonContourConnect> filteredContours;

		for (const auto& [contour, distance] : uniqueClosestContours | std::views::values)
			filteredContours.emplace_back(contour);

		return filteredContours;
	}

	template <typename P = Point>
	std::vector<PolygonContourConnect> collectContoursWithoutIntersection(const PolygonContours<P>& contours, const std::unordered_set<P, Hasher<P>, Hasher<P>>& exclude)
	{
		return collectContoursWithoutIntersection(contours.exterior, contours.interior, contours.normal, exclude);
	}

	//--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

	template <typename P = Point>
	PolygonContourConnect getClosestContourWithoutIntersection(const PolygonContours<P>& contours, const std::unordered_set<P, Hasher<P>, Hasher<P>>& exclude)
	{
		return getClosestContourWithoutIntersectionOriginal(contours.exterior, contours.interior, contours.normal, exclude);
	}

	template <typename P = Point>
	PolygonContourConnect getClosestContourWithoutIntersection(const PolygonContours<P>& contours)
	{
		return getClosestContourWithoutIntersection(contours, std::unordered_set<P, Hasher<P>, Hasher<P>>());
	}

	template <typename P = Point>
	std::pair<size_t, size_t> getClosestPointWithoutIntersection(const std::vector<P>& polygonA, const std::vector<P>& polygonB, const P& normal, std::unordered_set<P, Hasher<P>, Hasher<P>>& exclude)
	{
		float minDistance(FLT_MAX);
		std::pair result(SIZE_MAX, SIZE_MAX);

		auto isExcluded = [&](const P& point) { return exclude.contains(point); };

		for (size_t i = 0; i < polygonA.size(); ++i)
		{
			const auto& pointA = polygonA[i];

			if (isExcluded(pointA)) continue;

			for (size_t j = 0; j < polygonB.size(); ++j)
			{
				const auto& pointB = polygonB[j];

				if (isExcluded(pointB)) continue;

				auto dist = distance2(pointA, pointB);

				if (dist >= minDistance)
					continue;
				if (lineIntersectPolygon(polygonA, normal, pointA, pointB, false))
					continue;
				if (lineIntersectPolygon(polygonB, normal, pointA, pointB, true))
					continue;

				result = { i, j };
				minDistance = dist;
			}
		}

		return result;
	}

	template <typename P = Point>
	bool removeHubAndMakeNewHub(std::vector<P>& polygon, const P& hub, const P& normal, std::unordered_set<P, Hasher<P>, Hasher<P>>& hubs)
	{
		std::pair<size_t, size_t> hubA, hubB;

		if (!getConnectedIndexHub(polygon, hub, hubA, hubB))
			return false;

		auto hubA1 = polygon[hubA.first];
		auto hubA2 = polygon[hubA.second];
		auto hubB1 = polygon[hubB.first];
		auto hubB2 = polygon[hubB.second];

		auto [polygonA, polygonB] = removeConnectedHub(polygon, hubA, hubB);
		auto [indexA, indexB] = getClosestPointWithoutIntersection(polygonA, polygonB, normal, hubs);

		if (indexA == SIZE_MAX || indexB == SIZE_MAX)
			return false;

		storeConnectedPoints(hubs, polygonA, indexA, polygonB, indexB);
		unifyContourToExterior(polygonA, indexA, polygonB, indexB);

		swap(polygon, polygonA);

		hubs.erase(hubA1);
		hubs.erase(hubA2);
		hubs.erase(hubB1);
		hubs.erase(hubB2);

		return true;
	}

	template <typename P = Point>
	void connectImpossibleInteriorToExteriorPolygon(PolygonContours<P>& contours, std::unordered_set<P, Hasher<P>, Hasher<P>>& hubs)
	{
		auto& exterior = contours.exterior;
		auto& interior = contours.interior;
		auto& normal = contours.normal;

		std::vector<std::vector<P>> polygons;

		while (!contours.interior.empty())
		{
			auto connect = getClosestContourWithoutIntersection(contours);

			if (!connect.found())
				break;

			if (canUnifyContoursToExterior(connect, contours))
			{
				const auto& p = exterior[connect.exteriorVertex];

				if (!hubs.contains(p))
					return;

				if (!removeHubAndMakeNewHub(exterior, p, normal, hubs))
					return;

				connect = getClosestContourWithoutIntersection(contours, hubs);

				if (!connect.found())
					return;

				storeConnectedPoints(hubs, connect, contours);
				unifyContourToExterior(connect, contours);
			}
			else
			{
				auto& polygon = contours.interior[connect.index];

				polygons.emplace_back(std::move(polygon));

				contours.interior.erase(contours.interior.begin() + connect.index);
			}
		}

		if (!contours.interior.empty())
			throw std::runtime_error("interior vector is not empty");

		contours.interior.swap(polygons);
	}

	template <typename P = Point>
	void connectAllInteriorToExteriorPolygon(PolygonContours<P>& contours)
	{
		IteratorGuard guard(10000);

		if (contours.interior.empty()) return;

		std::vector<std::vector<P>> polygons;

		std::unordered_set<P, Hasher<P>, Hasher<P>> hubs;

		while (!contours.interior.empty())
		{
			if (!guard.iterate(contours.interior.size())) 
				break;

			auto connect = getClosestContourWithoutIntersection(contours, hubs);

			if (!connect.found())
				break;

			if (canUnifyContoursToExterior(connect, contours))
			{
				storeConnectedPoints(hubs, connect, contours);
				unifyContourToExterior(connect, contours);
			}
			else
			{
				auto& polygon = contours.interior[connect.index];

				polygons.emplace_back(std::move(polygon));

				contours.interior.erase(contours.interior.begin() + connect.index);
			}
		}

		if (contours.interior.empty() && polygons.empty())
			return;

		if (!contours.interior.empty())
			connectImpossibleInteriorToExteriorPolygon(contours, hubs);

		if (contours.interior.empty())
			contours.interior.swap(polygons);
		else
			contours.interior.insert(contours.interior.end(), std::make_move_iterator(polygons.begin()), std::make_move_iterator(polygons.end()));
	}

	template <typename P = Point>
	void connectAllInteriorToExteriorPolygonNEW(PolygonContours<P>& contours)
	{
		if (contours.interior.empty()) return;

		contours.setOrientation();

		std::vector<std::vector<P>> polygons;
		std::unordered_set<P, Hasher<P>, Hasher<P>> hubs;

		while (!contours.interior.empty())
		{
			auto collect = collectContoursWithoutIntersection(contours, hubs);

			if (collect.empty())
				break;

			bool found = false;

			for (const auto& contour : collect)
			{
				if (!contour.found())
					continue;

				found = true;

				if (canUnifyContoursToExterior(contour, contours))
					storeConnectedPoints(hubs, contour, contours);
				else
				{
					auto& polygon = contours.interior[contour.index];

					polygons.emplace_back(std::move(polygon));
				}
			}

			unifyContoursToExterior(collect, contours);

			if (!found)
				break;
		}

		if (contours.interior.empty() && polygons.empty())
			return;

		if (!contours.interior.empty())
			connectImpossibleInteriorToExteriorPolygon(contours, hubs);

		if (contours.interior.empty())
			contours.interior.swap(polygons);
		else
			contours.interior.insert(contours.interior.end(), std::make_move_iterator(polygons.begin()), std::make_move_iterator(polygons.end()));
	}


	template <typename P = Point>
	void preparePolygons(std::vector<P>& exterior, std::vector<std::vector<P>>& interior, const P& normal)
	{
		unify::removeConsecutiveEqualItems(exterior);
		unify::makeClockwise(exterior, normal);

		size_t index = 0;

		for (auto& polygon : interior)
		{
			if (index == 34)
				index = 34;

			unify::removeConsecutiveEqualItems(polygon);
			unify::makeCounterClockwise(polygon, normal);

			index++;
		}

		unify::removeInvalidInterior(interior);
	}

	template <typename P = Point>
	std::vector<P> unifyContours(std::vector<P>& exterior, std::vector<std::vector<P>>& interior, const P& normal)
	{
		unify::preparePolygons(exterior, interior, normal);

		PolygonContours<P> contours(std::move(exterior), std::move(interior), normal);

		unify::connectAllInteriorToExteriorPolygon(contours);

		return std::move(contours.exterior);
	}

	template <typename P = Point>
	std::vector<P> unifyContours(std::vector<P>& exterior, std::vector<std::vector<P>>& interior)
	{
		const auto normal = unify::normalPolygon(exterior);

		return std::move(unify::unifyContours(exterior, interior, normal));
	}

	template <typename P = Point>
	std::vector<P> unify(const std::vector<P>& exterior, const std::vector<std::vector<P>>& interior)
	{
		auto copyExterior(exterior);
		auto copyInterior(interior);

		return std::move(unify::unifyContours(copyExterior, copyInterior));
	}
}
