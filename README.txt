Developer Tshirts shopping mall open source  짱

Developer list
1. Cat
2. Octopus

---

## Rotating Calipers Geometry Utilities

This repository now includes a header/implementation pair that demonstrates how to:

- Represent precise 2D points with comparison and arithmetic operators
- Compute convex hulls using Andrew's monotone chain algorithm
- Run the rotating calipers technique to determine polygon diameter, minimum-area bounding boxes, and polygon width

### File Layout

- `include/rotating_calipers.hpp` – Public API for the geometry utilities
- `src/rotating_calipers.cpp` – Implementation of convex hull and rotating calipers routines
- `examples/rotating_calipers_example.cpp` – Minimal console program demonstrating usage

### Building the Example

Compile the example with any C++17-compatible compiler, for example:

```bash
g++ -std=c++17 -Iinclude examples/rotating_calipers_example.cpp src/rotating_calipers.cpp -o rotating_calipers_demo
./rotating_calipers_demo
```
