#include "Snow.h"

namespace snow
{
using namespace wi::scene;
using namespace wi::ecs;

bool NativeSnow::create(Scene& scene, const Ground& ground)
{
    // Wicked's native deform_updateCS operates on mesh vertices. Use a
    // regular lattice in world space so the fine pass can consume its
    // deformation without a GPU-to-CPU round trip or camera dependence.
    surface = scene.Entity_CreateObject("Snow / deformable surface");
    auto& object = *scene.objects.GetComponent(surface);
    object.meshID = surface;
    object.SetRenderable(false); // The displaced clipmap is the visible mesh.
    object.SetCastShadow(false);
    scene.materials.Create(surface);
    auto& mesh = scene.meshes.Create(surface);
    mesh.SetDeformable(true);
    mesh.SetQuantizedPositionsDisabled(true);
    constexpr int stride = NATIVE_CELLS + 1;
    mesh.vertex_positions.reserve(stride * stride);
    mesh.indices.reserve(6 * NATIVE_CELLS * NATIVE_CELLS);
    for (int z = 0; z < stride; ++z)
        for (int x = 0; x < stride; ++x)
        {
            mesh.vertex_positions.push_back(ground.point((float(x) / NATIVE_CELLS - .5f) * FIELD_SIZE,
                                                         (float(z) / NATIVE_CELLS - .5f) * FIELD_SIZE));
            mesh.vertex_normals.emplace_back(0, 1, 0);
            if (!x || !z)
                continue;
            const uint32_t i = z * stride + x;
            const uint32_t square[] = {i - stride - 1, i - 1, i, i - stride - 1, i, i - stride};
            mesh.indices.insert(mesh.indices.end(), square, square + 6);
        }
    auto& subset = mesh.subsets.emplace_back();
    subset.materialID = surface;
    subset.indexCount = uint32_t(mesh.indices.size());
    mesh.CreateRenderData();

    for (auto& id : colliders)
    {
        id = CreateEntity();
        scene.transforms.Create(id);
        auto& c = scene.colliders.Create(id);
        c.SetGPUEnabled(true);
        c.SetCPUEnabled(false);
    }
    return mesh.deformBuffer.IsValid() && mesh.streamoutBuffer.IsValid();
}

void NativeSnow::update(Scene& scene, const Simulation& s, const Walker& walker)
{
    if (s.reset || reset)
    {
        scene.meshes.GetComponent(surface)->ResetDeform();
        expires.fill(0);
        reset = false;
    }
    // The engine adds a 10 cm vertex radius in deform_updateCS. Account
    // for it here so both solves use the same physical ball radius.
    constexpr float padding = .10f;
    using Shape = ColliderComponent::Shape;
    auto place = [&](size_t i, Vec a, Vec b, float radius) {
        auto& c = *scene.colliders.GetComponent(colliders[i]);
        c.shape = (radius > .0f && length(a - b) > .0001f) ? Shape::Capsule : Shape::Sphere;
        c.offset = a;
        c.tail = b;
        c.radius = radius;
    };
    float deform = s.layers[DEFORM];
    place(0, s.pos, s.pos, deform > .1f ? Simulation::radius - padding : 0.f);
    auto boot = [&](int i, Vec p, float yaw) {
        Vec step = dir(yaw);
        place(i, p - step * .063f, p + step * .086f, .014f);
    };
    for (int i = 0; i < 2; ++i)
    {
        if (walker.active && deform > .1f)
            boot(i + 1, walker.feet[i] + dir(walker.yaw) * .036f + Vec(0, .114f, 0), walker.yaw);
        else
            place(i + 1, {}, {}, 0);
    }
    // Briefly retain one-shot pointer stamps so the native exponential
    // contact solver has time to converge, even at high frame rates.
    for (size_t i = 0; i < expires.size(); i++)
        if (expires[i] <= s.time)
            place(i + 3, {}, {}, 0);
    for (int i = 0; i < s.count; ++i)
    {
        const auto& stamp = s.strokes.shapes[i];
        if (stamp.a.w < -2.5f || stamp.a.w >= Simulation::radius || (walker.active && stamp.a.w < 0))
            continue;
        size_t slot = std::min_element(expires.begin(), expires.end()) - expires.begin();
        expires[slot] = s.time + .19f;
        Vec a{stamp.a.x, stamp.a.y, stamp.a.z}, b{stamp.b.x, stamp.b.y, stamp.b.z};
        if (stamp.a.w < 0)
            boot(int(slot + 3), a + Vec(0, .114f, 0), stamp.b.w);
        else
            place(slot + 3, a, b, std::max(.004f, stamp.a.w - padding));
    }
}
} // namespace snow
