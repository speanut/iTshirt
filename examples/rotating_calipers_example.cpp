#include <cassert>
#include <iomanip>
#include <iostream>
#include <vector>

#include "rotating_calipers.hpp"

int main() {
    using geometry::MinimumBoundingBox;
    using geometry::Point2D;

    std::vector<Point2D> points = {
        {0.0, 0.0}, {2.0, 0.2}, {2.5, 1.5}, {1.2, 2.3}, {0.0, 1.7},
        {1.0, 0.8}, {1.4, 1.1}, {0.5, 1.4}, {-0.2, 0.8}};

    const auto hull = geometry::convexHull(points);
    assert(hull.size() >= 3);

    const auto diameter = geometry::rotatingCalipersDiameter(hull);
    const MinimumBoundingBox boundingBox = geometry::minimumBoundingBox(hull);
    const double width = geometry::convexPolygonWidth(hull);

    std::cout << std::fixed << std::setprecision(6);

    std::cout << "Convex hull vertices (counter-clockwise):\n";
    for (const auto& vertex : hull) {
        std::cout << "  (" << vertex.x << ", " << vertex.y << ")\n";
    }

    std::cout << "\nDiameter endpoints:\n";
    std::cout << "  A: (" << diameter.pointA.x << ", " << diameter.pointA.y << ")\n";
    std::cout << "  B: (" << diameter.pointB.x << ", " << diameter.pointB.y << ")\n";
    std::cout << "  Distance: " << diameter.distance() << "\n";

    std::cout << "\nMinimum-area bounding box:\n";
    for (std::size_t i = 0; i < boundingBox.corners.size(); ++i) {
        const auto& corner = boundingBox.corners[i];
        std::cout << "  Corner " << i << ": (" << corner.x << ", " << corner.y << ")\n";
    }
    std::cout << "  Area: " << boundingBox.area << "\n";
    std::cout << "  Width: " << boundingBox.width << "\n";
    std::cout << "  Height: " << boundingBox.height << "\n";
    std::cout << "  Orientation angle (radians): " << boundingBox.angle << "\n";

    std::cout << "\nConvex polygon width: " << width << "\n";

    return 0;
}
