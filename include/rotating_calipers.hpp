#ifndef ROTATING_CALIPERS_HPP
#define ROTATING_CALIPERS_HPP

#include <array>
#include <cstddef>
#include <vector>

namespace geometry {

struct Point2D {
    double x{0.0};
    double y{0.0};

    Point2D() = default;
    Point2D(double x_coord, double y_coord);

    Point2D operator+(const Point2D& other) const;
    Point2D operator-(const Point2D& other) const;
    Point2D operator*(double scalar) const;
    Point2D operator/(double scalar) const;

    Point2D& operator+=(const Point2D& other);
    Point2D& operator-=(const Point2D& other);
    Point2D& operator*=(double scalar);
    Point2D& operator/=(double scalar);

    bool operator==(const Point2D& other) const;
    bool operator!=(const Point2D& other) const;
    bool operator<(const Point2D& other) const;
};

double dot(const Point2D& lhs, const Point2D& rhs);
double cross(const Point2D& lhs, const Point2D& rhs);
double cross(const Point2D& origin, const Point2D& a, const Point2D& b);
double normSquared(const Point2D& value);

typedef std::vector<Point2D> PointList;

PointList convexHull(PointList points);

struct DiameterResult {
    Point2D pointA{};
    Point2D pointB{};
    double distanceSquared{0.0};

    double distance() const;
};

DiameterResult rotatingCalipersDiameter(const PointList& hull);

typedef std::array<Point2D, 4> CornerArray;

struct MinimumBoundingBox {
    CornerArray corners{};
    Point2D center{};
    double area{0.0};
    double width{0.0};
    double height{0.0};
    double angle{0.0};
};

MinimumBoundingBox minimumBoundingBox(const PointList& hull);

double convexPolygonWidth(const PointList& hull);

}  // namespace geometry

#endif  // ROTATING_CALIPERS_HPP
