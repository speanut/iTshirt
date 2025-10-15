#include "rotating_calipers.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace geometry {
namespace {
constexpr double kEpsilon = 1e-12;

Point2D normalized(const Point2D& value) {
    const double lengthSquared = normSquared(value);
    if (lengthSquared <= kEpsilon) {
        return Point2D{0.0, 0.0};
    }
    const double length = std::sqrt(lengthSquared);
    return value / length;
}

std::size_t nextIndex(std::size_t index, std::size_t size) {
    return (index + 1) % size;
}
}  // namespace

Point2D::Point2D(double x_coord, double y_coord) : x(x_coord), y(y_coord) {}

Point2D Point2D::operator+(const Point2D& other) const { return Point2D{x + other.x, y + other.y}; }

Point2D Point2D::operator-(const Point2D& other) const { return Point2D{x - other.x, y - other.y}; }

Point2D Point2D::operator*(double scalar) const { return Point2D{x * scalar, y * scalar}; }

Point2D Point2D::operator/(double scalar) const { return Point2D{x / scalar, y / scalar}; }

Point2D& Point2D::operator+=(const Point2D& other) {
    x += other.x;
    y += other.y;
    return *this;
}

Point2D& Point2D::operator-=(const Point2D& other) {
    x -= other.x;
    y -= other.y;
    return *this;
}

Point2D& Point2D::operator*=(double scalar) {
    x *= scalar;
    y *= scalar;
    return *this;
}

Point2D& Point2D::operator/=(double scalar) {
    x /= scalar;
    y /= scalar;
    return *this;
}

bool Point2D::operator==(const Point2D& other) const {
    return std::abs(x - other.x) <= kEpsilon && std::abs(y - other.y) <= kEpsilon;
}

bool Point2D::operator!=(const Point2D& other) const { return !(*this == other); }

bool Point2D::operator<(const Point2D& other) const {
    if (std::abs(x - other.x) > kEpsilon) {
        return x < other.x;
    }
    return y < other.y;
}

double dot(const Point2D& lhs, const Point2D& rhs) { return lhs.x * rhs.x + lhs.y * rhs.y; }

double cross(const Point2D& lhs, const Point2D& rhs) { return lhs.x * rhs.y - lhs.y * rhs.x; }

double cross(const Point2D& origin, const Point2D& a, const Point2D& b) { return cross(a - origin, b - origin); }

double normSquared(const Point2D& value) { return dot(value, value); }

PointList convexHull(PointList points) {
    if (points.size() <= 1) {
        return points;
    }

    std::sort(points.begin(), points.end());
    points.erase(std::unique(points.begin(), points.end()), points.end());

    if (points.size() <= 1) {
        return points;
    }

    PointList lower;
    for (const Point2D& point : points) {
        while (lower.size() >= 2 && cross(lower[lower.size() - 2], lower[lower.size() - 1], point) <= kEpsilon) {
            lower.pop_back();
        }
        lower.push_back(point);
    }

    PointList upper;
    for (auto iterator = points.rbegin(); iterator != points.rend(); ++iterator) {
        while (upper.size() >= 2 && cross(upper[upper.size() - 2], upper[upper.size() - 1], *iterator) <= kEpsilon) {
            upper.pop_back();
        }
        upper.push_back(*iterator);
    }

    lower.pop_back();
    upper.pop_back();
    lower.insert(lower.end(), upper.begin(), upper.end());
    return lower;
}

double DiameterResult::distance() const { return std::sqrt(distanceSquared); }

DiameterResult rotatingCalipersDiameter(const PointList& hull) {
    const std::size_t size = hull.size();
    if (size == 0) {
        return DiameterResult{};
    }
    if (size == 1) {
        return DiameterResult{hull[0], hull[0], 0.0};
    }
    if (size == 2) {
        return DiameterResult{hull[0], hull[1], normSquared(hull[1] - hull[0])};
    }

    std::size_t j = 1;
    double bestDistanceSquared = 0.0;
    std::size_t bestI = 0;
    std::size_t bestJ = 1;

    for (std::size_t i = 0; i < size; ++i) {
        const std::size_t nextI = nextIndex(i, size);
        const Point2D edge = hull[nextI] - hull[i];

        while (std::abs(cross(edge, hull[nextIndex(j, size)] - hull[i])) >
               std::abs(cross(edge, hull[j] - hull[i])) + kEpsilon) {
            j = nextIndex(j, size);
        }

        const double distanceSquared = normSquared(hull[i] - hull[j]);
        if (distanceSquared > bestDistanceSquared + kEpsilon) {
            bestDistanceSquared = distanceSquared;
            bestI = i;
            bestJ = j;
        }

        const double altDistanceSquared = normSquared(hull[nextI] - hull[j]);
        if (altDistanceSquared > bestDistanceSquared + kEpsilon) {
            bestDistanceSquared = altDistanceSquared;
            bestI = nextI;
            bestJ = j;
        }
    }

    return DiameterResult{hull[bestI], hull[bestJ], bestDistanceSquared};
}

MinimumBoundingBox minimumBoundingBox(const PointList& hull) {
    const std::size_t size = hull.size();
    if (size == 0) {
        return MinimumBoundingBox{};
    }
    if (size == 1) {
        MinimumBoundingBox box;
        box.corners.fill(hull[0]);
        box.center = hull[0];
        return box;
    }
    if (size == 2) {
        MinimumBoundingBox box;
        box.corners[0] = hull[0];
        box.corners[1] = hull[1];
        box.corners[2] = hull[1];
        box.corners[3] = hull[0];
        box.center = (hull[0] + hull[1]) * 0.5;
        box.width = std::sqrt(normSquared(hull[1] - hull[0]));
        box.height = 0.0;
        box.area = 0.0;
        box.angle = std::atan2(hull[1].y - hull[0].y, hull[1].x - hull[0].x);
        return box;
    }

    MinimumBoundingBox bestBox;
    bestBox.area = std::numeric_limits<double>::infinity();

    auto computeInitialExtreme = [&](const Point2D& direction, bool findMaximum) {
        std::size_t index = 0;
        double extremum = dot(hull[0], direction);
        for (std::size_t i = 1; i < size; ++i) {
            const double projection = dot(hull[i], direction);
            if ((findMaximum && projection > extremum + kEpsilon) ||
                (!findMaximum && projection < extremum - kEpsilon)) {
                extremum = projection;
                index = i;
            }
        }
        return index;
    };

    const Point2D firstEdge = normalized(hull[1] - hull[0]);
    const Point2D firstNormal(-firstEdge.y, firstEdge.x);

    std::size_t right = computeInitialExtreme(firstEdge, true);
    std::size_t left = computeInitialExtreme(firstEdge, false);
    std::size_t top = computeInitialExtreme(firstNormal, true);
    std::size_t bottom = computeInitialExtreme(firstNormal, false);

    auto advanceMax = [&](std::size_t index, const Point2D& direction) {
        while (dot(hull[nextIndex(index, size)], direction) > dot(hull[index], direction) + kEpsilon) {
            index = nextIndex(index, size);
        }
        return index;
    };

    auto advanceMin = [&](std::size_t index, const Point2D& direction) {
        while (dot(hull[nextIndex(index, size)], direction) < dot(hull[index], direction) - kEpsilon) {
            index = nextIndex(index, size);
        }
        return index;
    };

    for (std::size_t i = 0; i < size; ++i) {
        const std::size_t nextI = nextIndex(i, size);
        const Point2D edge = hull[nextI] - hull[i];
        const double edgeLengthSquared = normSquared(edge);
        if (edgeLengthSquared <= kEpsilon) {
            continue;
        }
        const Point2D direction = edge / std::sqrt(edgeLengthSquared);
        const Point2D normal(-direction.y, direction.x);

        right = advanceMax(right, direction);
        left = advanceMin(left, direction);
        top = advanceMax(top, normal);
        bottom = advanceMin(bottom, normal);

        const double maxDirProjection = dot(hull[right], direction);
        const double minDirProjection = dot(hull[left], direction);
        const double maxNormalProjection = dot(hull[top], normal);
        const double minNormalProjection = dot(hull[bottom], normal);

        const double width = maxDirProjection - minDirProjection;
        const double height = maxNormalProjection - minNormalProjection;
        const double area = width * height;

        if (area + kEpsilon < bestBox.area) {
            CornerArray corners;
            auto fromProjections = [&](double dirProjection, double normalProjection) {
                return Point2D(direction.x * dirProjection + normal.x * normalProjection,
                               direction.y * dirProjection + normal.y * normalProjection);
            };

            corners[0] = fromProjections(minDirProjection, minNormalProjection);
            corners[1] = fromProjections(maxDirProjection, minNormalProjection);
            corners[2] = fromProjections(maxDirProjection, maxNormalProjection);
            corners[3] = fromProjections(minDirProjection, maxNormalProjection);

            bestBox.corners = corners;
            bestBox.width = width;
            bestBox.height = height;
            bestBox.area = area;
            bestBox.center = (corners[0] + corners[2]) * 0.5;
            bestBox.angle = std::atan2(direction.y, direction.x);
        }
    }

    if (!std::isfinite(bestBox.area)) {
        MinimumBoundingBox box;
        box.corners.fill(hull[0]);
        box.center = hull[0];
        return box;
    }

    return bestBox;
}

double convexPolygonWidth(const PointList& hull) {
    const std::size_t size = hull.size();
    if (size < 3) {
        return 0.0;
    }

    std::size_t j = 1;
    double bestWidth = std::numeric_limits<double>::infinity();

    for (std::size_t i = 0; i < size; ++i) {
        const std::size_t nextI = nextIndex(i, size);
        const Point2D edge = hull[nextI] - hull[i];
        const double edgeLength = std::sqrt(normSquared(edge));
        if (edgeLength <= kEpsilon) {
            continue;
        }

        while (std::abs(cross(edge, hull[nextIndex(j, size)] - hull[i])) >
               std::abs(cross(edge, hull[j] - hull[i])) + kEpsilon) {
            j = nextIndex(j, size);
        }

        const double height = std::abs(cross(edge, hull[j] - hull[i])) / edgeLength;
        if (height < bestWidth - kEpsilon) {
            bestWidth = height;
        }
    }

    if (!std::isfinite(bestWidth)) {
        return 0.0;
    }

    return bestWidth;
}

}  // namespace geometry
