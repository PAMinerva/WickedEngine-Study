#pragma once
#include "Simulation.h"

namespace snow
{
// The templates are shared by all the trees. One instance per branch up close,
// one per tree in the distance. The third vector holds local material data.
struct Vertex
{
    XMFLOAT4 p, n, detail;
};

struct Instance
{
    XMFLOAT4 pos, shape, colour;
};

struct Mesh
{
    std::vector<Vertex> vertices;
    std::vector<uint32_t> indices;
    std::vector<Instance> instances;

    uint32_t vertex(Vec p, Vec normal, float material, float occlusion, XMFLOAT4 attr = {});
    void quad(uint32_t a, uint32_t b, uint32_t c, uint32_t d);
    void cylinder(Vec bottom, Vec top, float r0, float r1, int sides, float material, float ao = 1);
};

struct Landscape
{
    static constexpr int kinds = Canopy::kinds;
    Mesh boughs[kinds], trunks, forest, farForest, peaks, sphere;
    std::vector<uint32_t> grid;
    static constexpr int across = 256, levels = 7, macroLevels = 3;
    uint32_t normalCount = 0;
    Landscape(const Ground& ground, Canopy& canopy);
};
} // namespace snow
