#pragma once
#include "../Snow.h"

namespace snow
{
// All events remain in Wicked's own input queue, even with a hidden window.
// This deliberately uses the same picking, keyboard and animation code as play.
struct Smoke
{
    static constexpr int lengthFrames = 1602;
    float startSlow = 0;
    int failures = 0, checks = 0;
    float grabX = 0, grabY = 0;

    void expect(bool pass, const char* name)
    {
        ++checks;
        if (!pass)
        {
            ++failures;
            fprintf(stderr, "Snow test failed: %s\n", name);
        }
    }

    Vec testStep{};
    float settled = 0, underBoot = 0, underBall = 0;
    Vec oldBall{};

    // Sample the mesh displacement texture after the actual contact passes.
    float depression(const SnowPath& path, Vec p, float radius = .09f)
    {
        wi::vector<uint8_t> data;
        int n = path.snow.resolution;
        bool ok = wi::helper::saveTextureToMemory(path.snow.mem[0], data);
        if (!ok || data.size() < size_t(n) * n * 8)
        {
            expect(false, "read displacement under boot");
            return 0;
        }
        int x = int((p.x / FIELD_SIZE + .5f) * n);
        int z = int((p.z / FIELD_SIZE + .5f) * n);
        int r = int(radius * n / FIELD_SIZE);
        float deepest = 0;
        for (int j = std::max(0, z - r); j <= std::min(n - 1, z + r); ++j)
            for (int i = std::max(0, x - r); i <= std::min(n - 1, x + r); ++i)
            {
                uint16_t bits;
                memcpy(&bits, data.data() + 8 * (j * n + i), sizeof(bits));
                deepest = std::max(deepest, -wi::math::f16tof32(bits));
            }
        return deepest;
    }

    // The local horizon must change when a boot breaks the surface, and
    // disappear again when covered. Read the actual half-resolution cache.
    void checkCavity(const SnowPath& path, Vec p, bool filled)
    {
        wi::vector<uint8_t> data;
        const int n = path.snow.resolution / 2;
        if (!wi::helper::saveTextureToMemory(path.snow.bounce, data) || data.size() < size_t(n) * n * 8)
        {
            expect(false, "read cavity light");
            return;
        }
        const int x = int((p.x / FIELD_SIZE + .5f) * n);
        const int z = int((p.z / FIELD_SIZE + .5f) * n);
        const int r = int(.09f * n / FIELD_SIZE);
        float sky = 1, bounce = 0;
        bool valid = true;
        for (int j = std::max(0, z - r); j <= std::min(n - 1, z + r); ++j)
            for (int i = std::max(0, x - r); i <= std::min(n - 1, x + r); ++i)
            {
                uint16_t bits[4];
                memcpy(bits, data.data() + 8 * (j * n + i), sizeof(bits));
                for (auto channel : bits)
                    valid &= std::isfinite(wi::math::f16tof32(channel));
                float a = wi::math::f16tof32(bits[0]), b = wi::math::f16tof32(bits[1]);
                valid &= a >= 0 && a <= 1 && b >= 0 && b <= 1.3f;
                sky = std::min(sky, a);
                bounce = std::max(bounce, b);
            }
        printf("Snow: sky %.5f, reflected %.5f after %s\n", sky, bounce, filled ? "fill" : "step");
        expect(valid, "finite, bounded sky and reflected light");
        if (filled)
            expect(sky > .99f && bounce < .01f, "no stale cavity light in fresh powder");
        else
        {
            expect(sky < .99f, "the opposite bank occludes sky");
            expect(bounce > .0001f, "the opposite bank reflects sunlight");
        }
    }

    // Measure both sides for an entire stride. A single frame can see
    // either a short kick or the quiet interval between two contacts.
    struct Transport
    {
        bool valid = true;
        double peak[2] = {};
        double simultaneous = 0, behind = 0, ahead = 0, outside = 0;
        double exchanged = 0, imbalance = 0;
    } transport;

    // Follow consecutive points of the same fracture on the GPU. An
    // ejected or re-kicked piece is no longer part of the folding bank.
    wi::vector<SnowClod> lastFolds;
    int folding = 0, rolledOut = 0, joints = 0;
    int crumbling = 0, descending = 0;
    Vec beforePivot{};
    float maxArc = 0, joinMotion = 0;
    int joined = 0, intact = 0, torn = 0;
    float onsetDrift = 0, heldDrift = 0, peeled = 0, maxSpan = 0;
    bool synchronous = true;

    // Pair each end with its root in the completed GPU readback. A split
    // produces at most two ends and can wrap around the fragment pool.
    void checkBonds()
    {
        for (size_t j = 0; j < lastFolds.size(); ++j)
        {
            const auto& c = lastFolds[j];
            if (c.state != CLOD_LIFTING || c.radius <= 0 || c.bond.x == 0)
                continue;
            for (size_t i = 1; i <= 2; ++i)
            {
                size_t k = (j + CLOD_CAPACITY - i) % CLOD_CAPACITY;
                if (k >= lastFolds.size())
                    continue;
                const auto& root = lastFolds[k];
                if (root.state != CLOD_LIFTING || root.radius <= 0 || root.bond.x != 0 || root.bond.z != c.bond.z)
                    continue;
                synchronous &= std::abs(c.velocity.y - root.velocity.y) < .0001f;
                Vec tangent{c.seam.x, 0, c.seam.y};
                Vec drift = flat(c.pos - root.pos) - tangent * c.bond.x;
                if (c.velocity.y >= .75f)
                {
                    ++joined;
                    maxSpan = std::max(maxSpan, length(c.pos - root.pos) / (c.radius + root.radius));
                    onsetDrift = std::max(onsetDrift, length(drift));
                }
                else if (c.velocity.y < .5f && c.bond.w < .1f)
                {
                    ++intact;
                    heldDrift = std::max(heldDrift, length(drift));
                }
                else if (c.velocity.y < .5f && c.bond.w > .6f)
                {
                    ++torn;
                    peeled = std::max(peeled, -dot(drift, unit(flat(root.velocity))));
                }
                break;
            }
        }
    }

    void checkFolds(const SnowPath& path)
    {
        const auto& r = path.snow;
        if (path.sim.nativeOnly)
            return;
        wi::vector<uint8_t> data;
        if (r.fragmentCount && (!wi::helper::saveBufferToMemory(r.chunks, data)
                                || data.size() < r.fragmentCount * sizeof(SnowClod)))
        {
            expect(false, "read the folding bank");
            return;
        }
        for (size_t j = 0; j < lastFolds.size() && j < r.fragmentCount; ++j)
        {
            const SnowClod& a = lastFolds[j];
            bool falling = a.state == CLOD_FALLING && a.bond.y < 0;
            if (a.radius <= 0 || (!falling && a.state != CLOD_LIFTING))
                continue;
            SnowClod b;
            memcpy(&b, data.data() + j * sizeof(b), sizeof(b));
            if (a.seed != b.seed || b.radius <= 0)
                continue;
            if (falling)
            {
                if (b.bond.y < 0)
                {
                    ++crumbling;
                    descending += b.pos.y < a.pos.y - .001f;
                }
                continue;
            }
            if (b.state != CLOD_EMBEDDED && b.state != CLOD_LIFTING)
                continue;
            Vec delta = flat(b.pos - a.pos);
            maxArc = std::max(maxArc, length(flat(a.velocity)));
            rolledOut += dot(delta, unit(flat(a.velocity))) > .0007f;
            ++folding;
            if (b.state == CLOD_EMBEDDED)
            {
                ++joints;
                joinMotion += length(delta);
            }
        }
        lastFolds.resize(r.fragmentCount);
        if (!lastFolds.empty())
            memcpy(lastFolds.data(), data.data(), lastFolds.size() * sizeof(SnowClod));
        checkBonds();
        if (path.frames != 798)
            return;
        printf("Snow: %d / %d outward movements, %.2f mm max travel, %.2f mm mean final shift\n",
               rolledOut, folding, maxArc * 1000, joinMotion * 1000 / std::max(1, joints));
        printf("Snow: fracture samples %d joined, %d held, %d torn, max %.3f / %.3f / %.3f mm, span %.2f\n",
               joined, intact, torn, onsetDrift * 1000, heldDrift * 1000, peeled * 1000, maxSpan);
        printf("Snow: %d / %d falling chip samples descend more than a millimetre\n", descending, crumbling);
        expect(descending > 10 && descending > crumbling * .65f, "loose grains drop into the cut");
        expect(joined >= 3 && synchronous && onsetDrift < .0001f, "a new split rises as one piece");
        expect(maxSpan < 1.10f, "ends touch the slab during the initial lift");
        expect(intact && heldDrift < .0032f, "supported ends stay attached");
        expect(torn && peeled > .002f && peeled < .029f, "a weak end can peel back into the cut");
        expect(folding >= 12 && rolledOut > .45f * folding, "the hinge carries the slab outwards");
        expect(maxArc > .008f && maxArc < .015f, "a rising piece stays within 15 mm of its root");
        expect(joints >= 3 && joinMotion < joints * .003f, "the lateral fold comes to rest before embedding");
    }

    void checkTransport(const SnowPath& path)
    {
        const auto& r = path.snow;
        if (path.sim.nativeOnly)
        {
            if (path.frames == 798)
                expect(!r.mobileSteps, "native mesh bypasses surface transport");
            return;
        }
        const int n = r.resolution / 2;
        wi::vector<uint8_t> data;
        if (!r.mobileSteps || !wi::helper::saveTextureToMemory(r.mobile[r.mobileIndex], data)
            || data.size() < size_t(n) * n * 8)
        {
            expect(false, "read moving surface layer during a step");
            return;
        }
        const Vec side = dir(path.walker.yaw + pi * .5f);
        const Vec forward = dir(path.walker.yaw);
        const float pitch = FIELD_SIZE / n;
        const double litres = pitch * pitch * 1000;
        double moving[2] = {}, net = 0, outside = 0, ahead = 0, behind = 0;
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i)
            {
                uint16_t bits[4];
                memcpy(bits, data.data() + 8 * (j * n + i), sizeof(bits));
                if (!(bits[0] | bits[1] | bits[2] | bits[3]))
                    continue;
                float amount = wi::math::f16tof32(bits[0]);
                Vec v{wi::math::f16tof32(bits[1]), 0, wi::math::f16tof32(bits[2])};
                float change = wi::math::f16tof32(bits[3]);
                transport.valid &= amount >= 0 && amount <= .20f && length(v) <= r.frame.bedMotion.w + .002f;
                net += change;
                transport.exchanged += std::abs(change) * litres * .5;
                if (amount < .00004f)
                    continue;
                Vec p{(i + .5f) * pitch - FIELD_SIZE * .5f, 0, (j + .5f) * pitch - FIELD_SIZE * .5f};
                // The ball is dropped when switching to the walking view.
                // Its own impact is several metres ahead of this stride.
                // Include every cell in the volume balance above.
                if (std::abs(dot(p - path.walker.position, forward)) > 1.f)
                    continue;
                float lateral = dot(p - path.walker.position, side);
                if (std::abs(lateral) < Simulation::strideRadius)
                    continue;
                int leg = lateral > 0 ? 1 : 0;
                float along = dot(p - path.walker.feet[leg], forward);
                if (std::abs(lateral) > .43f)
                    outside += amount;
                else if (along < -.16f)
                    behind += amount;
                else if (along > .28f)
                    ahead += amount;
                else if (dot(side, v) * lateral > .04f)
                    moving[leg] += amount;
            }
        transport.imbalance += std::abs(net) * litres;
        for (int leg = 0; leg < 2; ++leg)
            transport.peak[leg] = std::max(transport.peak[leg], moving[leg] * litres);
        transport.simultaneous = std::max(transport.simultaneous, std::min(moving[0], moving[1]) * litres);
        transport.ahead = std::max(transport.ahead, ahead * litres);
        transport.behind = std::max(transport.behind, behind * litres);
        transport.outside = std::max(transport.outside, outside * litres);
        if (path.frames != 798)
            return;
        printf("Snow: %.3f / %.3f L moving laterally, %.4f L together, %.4f L behind, %.4f L ahead, %.4f L far, "
               "%.5f L drift, %.3f L exchanged\n",
               transport.peak[0], transport.peak[1], transport.simultaneous, transport.behind, transport.ahead,
               transport.outside, transport.imbalance, transport.exchanged);
        expect(transport.valid, "bounded snow mass and velocity");
        expect(std::min(transport.peak[0], transport.peak[1]) > .01, "both shins displace powder");
        expect(transport.simultaneous < .005, "no continuous push on both sides");
        expect(transport.behind < .005, "loose snow stops behind the passing boot");
        expect(transport.ahead < .005, "no bow wave ahead of the shins");
        expect(transport.outside < .005, "distant snow stays still");
        expect(transport.exchanged > .01 && transport.imbalance < transport.exchanged * .01,
               "transport conserves the local volume");
    }

    // The slack above each new cut decays in place. Check the two
    // flanks separately, independently of the visible cloud of powder.
    void checkCollapse(const SnowPath& path)
    {
        const auto& r = path.snow;
        const int n = r.resolution;
        wi::vector<uint8_t> data;
        if (!wi::helper::saveTextureToMemory(r.yielding, data) || data.size() != size_t(n) * n * 4)
        {
            expect(false, "read the settling layer");
            return;
        }
        Vec ahead = dir(path.walker.yaw);
        Vec right{ahead.z, 0, -ahead.x};
        float pitch = FIELD_SIZE / n;
        float leftBank = 0, rightBank = 0, front = 0, distantDrop = 0, peak = 0;
        bool monotone = true;
        for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i)
            {
                uint32_t bits;
                memcpy(&bits, data.data() + 4 * (j * n + i), sizeof(bits));
                if (!bits)
                    continue;
                float height = wi::math::f16tof32(uint16_t(bits));
                float support = wi::math::f16tof32(uint16_t(bits >> 16));
                monotone &= support >= 0 && support <= height && height <= .56f;
                peak = std::max(peak, height);
                Vec p{(i + .5f) * pitch - FIELD_SIZE * .5f, 0, (j + .5f) * pitch - FIELD_SIZE * .5f};
                Vec delta = p - path.walker.position;
                float x = dot(delta, right), z = dot(delta, ahead);
                if (std::abs(x) > .43f || z < -.52f || z > .64f)
                    distantDrop = std::max(distantDrop, height);
                if (std::abs(z) < .085f && std::abs(x) > .16f && std::abs(x) < .32f)
                    (x < 0 ? leftBank : rightBank) += height;
                if (z > .13f && z < .36f && std::abs(x) < .16f)
                    front += height;
            }
        const float litres = pitch * pitch * 1000;
        printf("Snow: settling at %d, %.3f / %.3f / %.3f L left, right, ahead, %.2f mm max, %.2f mm far\n",
               path.frames, leftBank * litres, rightBank * litres, front * litres, peak * 1000, distantDrop * 1000);
        expect(monotone && distantDrop < .001f, "bounded local collapse without upward rebound");
        if (path.sim.nativeOnly || path.frames == 891)
            expect(peak == 0, "no pending collapse at rest or on the native mesh");
        else if (path.frames == 798)
        {
            expect(std::min(leftBank, rightBank) * litres > .01f, "both banks yield at the step");
            expect(front * litres > .02f, "the leading edge compresses in stages");
        }
        else if (path.frames == 819)
        {
            expect(peak > .0004f && peak < .035f && front > 0, "last step finishes settling just ahead of the boots");
            expect(path.snow.frame.wading.z == 0, "the shin plume switches off during the stop");
        }
        else if (path.frames == 847)
        {
            float travel = length(flat(path.walker.position - beforePivot));
            printf("Snow: brief turn, body travelled %.2f mm\n", 1000 * travel);
            expect(travel > 0 && travel < .03f && peak > .001f, "a small change of stance can dislodge snow");
        }
    }

    // Compare the visible shell with the physical bed across one dry
    // step. Resample the same band after the walker has moved on.
    Vec bandCentre{}, bandDirection{};
    wi::vector<float> band;
    void checkSurface(const SnowPath& path)
    {
        const auto& r = path.snow;
        const int n = r.resolution;
        wi::vector<uint8_t> base, visible;
        bool first = path.frames == 798;
        if (!wi::helper::saveTextureToMemory(r.mem[1], visible) || visible.size() < size_t(n) * n * 8 ||
            (first && (!wi::helper::saveTextureToMemory(r.mem[0], base) || base.size() != visible.size())))
        {
            expect(false, "read the rendered snow and physical bed");
            return;
        }
        if (first)
        {
            bandDirection = dir(path.walker.yaw);
            bandCentre = path.walker.position - bandDirection * .66f;
        }
        const Vec side{bandDirection.z, 0, -bandDirection.x};
        const float pitch = FIELD_SIZE / n;
        auto at = [](const wi::vector<uint8_t>& data, int index) {
            uint16_t bits;
            memcpy(&bits, data.data() + index * 8, sizeof(bits));
            return wi::math::f16tof32(bits);
        };
        float peak = 0, outerRelief = 0, change = 0, uneven = 0;
        float upperWidth = 0, lowerWidth = 0;
        float lifted = 0, attached = 0, run = 0;
        int banks = 0;
        size_t active = 0, k = 0;
        const int rows = int(.21f / pitch), columns = int(.75f / pitch);
        for (int j = -rows; j <= rows; ++j)
        {
            const size_t row = band.size();
            float low = 1, high = -1;
            for (int i = -columns; i <= columns; ++i)
            {
                Vec p = bandCentre + bandDirection * (j * pitch) + side * (i * pitch);
                int x = int((p.x / FIELD_SIZE + .5f) * n);
                int z = int((p.z / FIELD_SIZE + .5f) * n);
                if (x < 0 || z < 0 || x >= n || z >= n)
                    continue;
                float h = at(visible, z * n + x);
                if (!first)
                {
                    if (k < band.size())
                        change = std::max(change, std::abs(h - band[k++]));
                    continue;
                }
                band.push_back(h);
                float relief = std::abs(h - at(base, z * n + x));
                peak = std::max(peak, relief);
                active += relief > .001f;
                if (std::abs(i * pitch) > .43f)
                    outerRelief = std::max(outerRelief, relief);
                // Across the central 20 cm, a boot impression is fine.
                // A blade of unbroken snow between the boots is not.
                if (std::abs(i * pitch) < .10f)
                {
                    low = std::min(low, h);
                    high = std::max(high, h);
                }
            }
            if (first)
            {
                uneven = std::max(uneven, high - low);
                // The first steps cross the transition to deep snow. Compare
                // widths relative to the local floor, including both sides.
                const float floor = .5f * (low + high);
                for (size_t sample = row; sample < band.size(); ++sample)
                {
                    if (band[sample] < .15f * floor)
                        upperWidth += pitch;
                    if (band[sample] < .70f * floor)
                        lowerWidth += pitch;
                }
                // Start at the floor and find where each wall comes within
                // 1 cm of grade. Count the raised cross section within one
                // crust sample radius of that edge, plus the total bank.
                if (band.size() - row == size_t(2 * columns + 1))
                {
                    for (int sign : {-1, 1})
                    {
                        int edge = 0, crest = 0;
                        float top = 0;
                        for (int i = 1; i * pitch <= .43f; ++i)
                        {
                            float h = band[row + (columns + sign * i)];
                            if (!edge && h >= -.010f)
                                edge = i;
                            if (h <= 0)
                                continue;
                            if (h > top)
                            {
                                top = h;
                                crest = i;
                            }
                            lifted += h;
                            if ((i - edge) * pitch <= .055f)
                                attached += h;
                        }
                        if (top > .01f)
                        {
                            int end = crest;
                            while (end < columns && band[row + (columns + sign * end)] > top * .15f)
                                ++end;
                            run += (end - crest) * pitch;
                            ++banks;
                        }
                    }
                }
            }
        }
        if (first)
        {
            printf("Snow: %.2f mm relief, %.2f mm far, %.2f mm across the floor\n", peak * 1000, outerRelief * 1000,
                   uneven * 1000);
            expect(path.sim.nativeOnly ? peak == 0 : (active > 32 && peak < .052f), "local and bounded crust relief");
            expect(path.sim.nativeOnly || uneven < .145f, "a continuous floor between the boots");
            expect(outerRelief < .001f, "no distant ridge around the track");
            if (!path.sim.nativeOnly)
            {
                upperWidth /= 2 * rows + 1;
                lowerWidth /= 2 * rows + 1;
                printf("Snow: %.1f / %.1f cm wide at 15%% / 70%% depth\n", upperWidth * 100, lowerWidth * 100);
                expect(lowerWidth > .23f && upperWidth < .66f, "the opening stays local to the stride");
                expect(upperWidth - lowerWidth > .15f, "the trench flares above the boot tracks");
                const float litres = pitch * 1000.f / (2 * rows + 1);
                printf("Snow: %.3f of %.3f L/m on the shoulders\n", attached * litres, lifted * litres);
                printf("Snow: mean outer slope spans %.1f cm over %d sections\n",
                       100 * run / std::max(1, banks), banks);
                expect(banks && run > .055f * banks && run < .20f * banks, "a gradual, local outer bank");
                expect(attached * litres > .30f, "a visible bank rises from the cut");
                expect(attached > .55f * lifted, "displaced snow joins the wall instead of a separate strip");
            }
        }
        else
        {
            printf("Snow: %.3f mm late surface displacement\n", change * 1000);
            expect(k && k == band.size() && change < .001f, "no wake in the rendered crust after a step");
        }
    }

    // A real brush must release nearby boughs only. Compare the GPU pose
    // consumed by branchVS and its shadow pass with the contact state.
    int peakTwigClods = 0, peakTwigMist = 0;
    size_t branchesDown(const Simulation& s, size_t tree)
    {
        const auto& c = s.canopy.crowns[tree];
        size_t down = 0;
        for (size_t j = c.first; j < c.end; ++j)
            down += s.canopy.limbs[j].load < .9f;
        return down;
    }

    void checkCanopy(const SnowPath& path)
    {
        const auto& s = path.sim;
        size_t count = branchesDown(s, 4);
        printf("Snow: %zu touched boughs, peak %d clods and %d wisps\n", count, peakTwigClods, peakTwigMist);
        expect(count > 0 && count <= 5, "a passing shoulder only clears a few boughs");
        expect(peakTwigClods > 0 && peakTwigMist > 0, "a brush releases clods and loose powder");
        expect(s.handhold(path.walker.position).tree == 4, "a low branch is within reach");
        wi::vector<uint8_t> data;
        bool valid = wi::helper::saveBufferToMemory(path.snow.branchMotion, data)
                     && data.size() >= sizeof(XMFLOAT2) * s.canopy.limbs.size();
        const auto& c = s.canopy.crowns[4];
        if (valid)
        {
            for (size_t j = 0; j < s.canopy.limbs.size(); ++j)
            {
                XMFLOAT2 pose;
                memcpy(&pose, data.data() + j * sizeof(pose), sizeof(pose));
                const auto& branch = s.canopy.limbs[j];
                if (branch.load < .9f)
                    valid &= j >= c.first && j < c.end && std::abs(pose.x - branch.load) < .02f && pose.y > .05f;
                else
                    valid &= pose.x == 1 && pose.y == 0;
            }
        }
        expect(valid, "only struck branches bend and uncover their needles on GPU");
    }

    void checkReload(const Simulation& s)
    {
        Simulation test;
        test.ground = s.ground;
        test.canopy = s.canopy;
        test.clear(true);
        test.fall = 0;
        test.wind = .75f;
        test.put(test.ground.point(0, 0) + Vec(0, .35f, 0));
        // Follow a piece freed 37 ms into the shot, once at each
        // extreme. Neither the waiting period nor the trajectory may
        // acquire a full frame of extra gravity on a slow machine.
        auto fallAt = [&](int hz) {
            test.clear(true);
            Vec start = test.ground.point(2, 0) + Vec(0, 3, 0);
            test.particles.push_back({start, .04f, {.9f, -.8f, .1f}, -.037f, 2.f, .2f, 1, PARTICLE_TWIG});
            for (int step = 0; step < 2 * hz / 5; ++step)
            {
                test.count = 0;
                test.step(1.f / hz);
            }
            return test.particles.empty() ? start : test.particles.front().pos;
        };
        Vec slow = fallAt(15);
        Vec fast = fallAt(120);
        float error = length(fast - slow);
        printf("Snow: branch drop at 15 and 120 Hz differs by %.4f mm\n", error * 1000);
        expect(error < .0003f && slow.x > 2.22f, "a delayed release is stable across frame rates");
        test.clear(true);
        expect(test.handhold({}).tree == TREE_COUNT, "no remote shake from the clearing");
        test.enabled[COVER] = false;
        test.layers[COVER] = 0;
        expect(!test.unload(4) && test.particles.empty(), "no snow released with bare branches");
        test.enabled[COVER] = true;
        test.layers[COVER] = 1;
        expect(test.unload(4), "a loaded crown can be shaken");
        const auto& c = test.canopy.crowns[4];
        float residual = test.ground.trees[4].load;
        size_t landings = 0, retained = 0;
        for (size_t k = c.first; k < c.end; ++k)
        {
            auto& b = test.canopy.limbs[k];
            retained += b.load * b.weight >= .13f;
        }
        for (int i = 0; i < 180; ++i)
        {
            test.count = 0;
            test.step(1.f / 30);
            landings += test.landingCount;
        }
        printf("Snow: %zu branch landings, %zu of %zu boughs with residual cover\n", landings, retained, c.end - c.first);
        expect(landings > 0 && retained > 0 && retained < c.end - c.first, "shaking sheds snow but leaves some cover");
        expect(test.ground.trees[4].load == residual && !test.unload(4), "wind alone cannot restore the canopy");
        test.fall = 1;
        test.step(.05f);
        expect(test.ground.trees[4].load > residual, "snowfall restores a thin layer on the branches");
        test.fresh = 1;
        for (int i = 0; i < 90; ++i)
            test.step(1.f / 30);
        expect(branchesDown(test, 4) == 0 && test.unload(4), "fresh snow makes a second shower possible");
    }

    void checkSupply(const Ground& original)
    {
        Simulation test;
        test.ground = original;
        // Repeat exactly the same 3.9 m sweep at two distinct step sizes,
        // then move sideways onto the untouched strip. Check both tools.
        for (bool legs : {false, true})
        {
            size_t previous = 0;
            for (int rate : {30, 120})
            {
                test.clear();
                test.snowType = legs ? DEEP : FRESH;
                test.velocity = {0, 0, 1.3f};
                test.crust = {29453};
                float swept = 0;
                auto pass = [&](float offset, bool backwards) {
                    swept = 0;
                    int steps = 3 * rate;
                    test.fragments.clear();
                    auto point = [&](int i) {
                        auto p = test.ground.point(offset, (backwards ? -1.f : 1.f) * (float(i) / steps - .5f) * 3.9f);
                        p.y += legs ? -.40f : .164f;
                        return p;
                    };
                    for (int i = 0; i < steps; ++i)
                    {
                        test.count = 0;
                        if (legs)
                            swept += test.plow(point(i), point(i + 1), Simulation::strideRadius);
                        else
                            test.roll(point(i), point(i + 1), Simulation::radius);
                    }
                    return test.fragments.size();
                };
                size_t first = pass(0, false);
                if (legs)
                {
                    // Count the original bank and the newly released grains
                    // separately. A break can have two joined ends and one
                    // to four loose pieces without increasing its volume.
                    size_t loose = 0, roots = 0;
                    float volume = 0, retained = 0;
                    for (const auto& c : test.fragments)
                    {
                        loose += c.state == CLOD_RAVEL;
                        volume += c.radius * c.radius * c.radius;
                        if (c.state == CLOD_SHOULDER && c.bond.x == 0)
                        {
                            ++roots;
                            retained += c.bond.y * c.bond.y * c.bond.y;
                        }
                    }
                    expect(.41f * volume <= retained && retained <= .74f * volume, "bank and loose grains share the break");
                    expect(roots > 12 && roots < 69 && first - loose < 120, "bounded initial fracture count");
                    expect(loose >= roots && loose <= 4 * roots && first < 280, "loose grains per fracture");
                }
                else
                    expect(first > 4 && first < 120, "bounded initial fracture count");
                float fresh = swept;
                size_t revisit = pass(0, true);
                float retraced = swept;
                size_t untouched = pass(.41f, false);
                if (legs)
                    expect(fresh > 3.f && retraced < .25f * fresh && swept > .65f * fresh,
                           "shin spray follows fresh powder and fades on a retraced path");
                expect(revisit * 3 < first && untouched > first / 2, "less discharge on a repeat pass");
                if (previous)
                    expect(std::abs(int(first) - int(previous)) < 4, "distance-based fragment emission");
                previous = first;
            }
        }
        // Splitting a slab may change piece count but must neither create
        // extra snow nor shift the random stream for the next contact.
        test.clear(true);
        test.snowType = DEEP;
        constexpr int slabs = 32;
        for (int i = 0; i < slabs; ++i)
            test.crumble({}, {1, 0, 0}, .052f, CLOD_LIP);
        float volume = 0;
        for (const auto& c : test.fragments)
        {
            float ratio = c.radius / .052f;
            volume += ratio * ratio * ratio;
        }
        expect(test.fragments.size() > slabs && test.fragments.size() <= 3 * slabs, "thick lips shed small chips");
        expect(std::abs(volume - slabs) < .0005f, "fracture preserves the volume of the parent");
        const auto seed = test.crust.state;
        test.clear(true);
        test.snowType = FRESH;
        for (int i = 0; i < slabs; ++i)
            test.crumble({}, {1, 0, 0}, .052f, CLOD_LIP);
        expect(test.fragments.size() == slabs && test.crust.state == seed, "independent fracture randomness");

        test.clear(true);
        test.snowType = DEEP;
        for (int i = 0; i < slabs; ++i)
            test.crumble({}, {1, 0, 0}, .052f, CLOD_SHOULDER);
        const SnowClod* root = nullptr;
        bool matched = true;
        volume = 0;
        for (const auto& c : test.fragments)
        {
            float ratio = c.radius / .052f;
            volume += ratio * ratio * ratio;
            if (c.bond.x == 0)
                root = &c;
            else if (root)
            {
                float span = c.bond.x > 0 ? root->seam.w + c.seam.z : root->seam.z + c.seam.w;
                matched &= root->bond.z == c.bond.z && root->bond.y == c.bond.y
                        && length(c.pos - root->pos) == 0 && std::abs(span - std::abs(c.bond.x)) < 1e-6f;
            }
            else
                matched = false;
        }
        expect(matched && test.fragments.size() > slabs, "a slab starts on a single hinge with matching faces");
        expect(std::abs(volume - slabs) < .0005f && test.crust.state == seed, "splitting a shoulder preserves supply");

        test.clear();
        test.snowType = FRESH;
        Vec boot = test.ground.point(0, 0);
        test.foot(boot, 0, true);
        test.foot(boot, 0, true);
        expect(test.footfalls[0].powder > .4f && test.footfalls[1].powder < .1f,
               "a second step on a packed sole has little spray");
    }

    void checkPieces(const SnowPath& path)
    {
        const auto& r = path.snow;
        if (path.sim.nativeOnly)
        {
            expect(r.fragmentCount == 0, "native terrain bypasses fracture pass");
            return;
        }
        wi::vector<uint8_t> data;
        bool valid = wi::helper::saveBufferToMemory(r.chunks, data);
        if (!valid || data.size() < r.fragmentCount * sizeof(SnowClod))
        {
            expect(false, "read pieces after landing");
            return;
        }
        int remaining = 0, moving = 0;
        for (uint32_t j = 0; j < r.fragmentCount; ++j)
        {
            SnowClod c;
            memcpy(&c, data.data() + j * sizeof(c), sizeof(c));
            valid &= std::isfinite(c.radius) && std::isfinite(c.pos.y);
            if (c.radius <= 0)
                continue;
            remaining++;
            moving += c.state != CLOD_EMBEDDED;
        }
        expect(valid && r.fragmentCount > 0, "finite fragment buffer");
        expect(remaining > 0 && remaining < 65 && remaining < int(r.fragmentCount),
               "fine debris has joined the surface");
        expect(moving == 0, "no fragments hang in the air after settling");
    }

#if defined(SDL2) || defined(SDL3)
    void feed(SnowPath& path)
    {
        int f = path.frames + 1;
        auto button = [&](int at, SDL_Scancode code, int duration = 1) {
            if (f != at && f != at + duration)
                return;
            SDL_Event e{};
#ifdef SDL2
            e.type = f == at ? SDL_KEYDOWN : SDL_KEYUP;
            e.key.keysym.scancode = code;
            e.key.keysym.sym = SDL_GetKeyFromScancode(code);
#else
            e.type = f == at ? SDL_EVENT_KEY_DOWN : SDL_EVENT_KEY_UP;
            e.key.scancode = code;
            e.key.key = SDL_GetKeyFromScancode(code, SDL_KMOD_NONE, false);
#endif
            wi::input::sdlinput::ProcessEvent(e);
        };
        auto pointer = [&](float x, float y) {
            SDL_Event e{};
#ifdef SDL2
            e.type = SDL_MOUSEMOTION;
#else
            e.type = SDL_EVENT_MOUSE_MOTION;
#endif
            e.motion.x = int(x * path.GetPhysicalWidth());
            e.motion.y = int(y * path.GetPhysicalHeight());
            wi::input::sdlinput::ProcessEvent(e);
        };
        auto mouse = [&](int start, int end, int b = SDL_BUTTON_LEFT) {
            if (f != start && f != end)
                return;
            SDL_Event e{};
#ifdef SDL2
            e.type = f == start ? SDL_MOUSEBUTTONDOWN : SDL_MOUSEBUTTONUP;
#else
            e.type = f == start ? SDL_EVENT_MOUSE_BUTTON_DOWN : SDL_EVENT_MOUSE_BUTTON_UP;
#endif
            e.button.button = uint8_t(b);
            wi::input::sdlinput::ProcessEvent(e);
        };
        button(6, SDL_SCANCODE_2);
        button(8, SDL_SCANCODE_F1);
        if (f == 9)
        {
            Vec p = path.sim.ground.point(3.21f, -3.39f) + Vec(0, .049f, 0);
            path.sim.particles.push_back({p, .036f, {0, -3.15f, 0}, 0, 1, .7f, 1, .43f});
        }
        button(10, SDL_SCANCODE_DOWN);
        button(12, SDL_SCANCODE_RETURN);
        button(14, SDL_SCANCODE_RETURN);
        button(16, SDL_SCANCODE_F1);
        button(18, SDL_SCANCODE_C);
        button(20, SDL_SCANCODE_C);
        if (f == 24)
            pointer(.46f, .68f);
        mouse(24, 25);
        if (f >= 28 && f < 36)
            pointer(.32f + (f - 28) * .035f, .46f);
        mouse(28, 36);
        if (f == 42)
        {
            SDL_Event e{};
#ifdef SDL2
            e.type = SDL_MOUSEWHEEL;
#else
            e.type = SDL_EVENT_MOUSE_WHEEL;
#endif
            e.wheel.y = 1;
            wi::input::sdlinput::ProcessEvent(e);
        }
        if (f >= 45 && f < 48)
            pointer(.5f + (f - 45) * .045f, .46f);
        mouse(45, 48, SDL_BUTTON_RIGHT);
        button(53, SDL_SCANCODE_TAB);
        button(56, SDL_SCANCODE_W, 65);
        button(62, SDL_SCANCODE_LSHIFT, 50);
        button(70, SDL_SCANCODE_SPACE);
        button(136, SDL_SCANCODE_TAB);
        button(140, SDL_SCANCODE_F);
        button(142, SDL_SCANCODE_4);
        button(146, SDL_SCANCODE_1);
        button(150, SDL_SCANCODE_R);
        if (f == 216)
        {
            XMFLOAT3 projected;
            auto& camera = *path.camera;
            XMStoreFloat3(&projected, XMVector3Project(XMLoadFloat3(&path.sim.pos), 0, 0, 1, 1, 0, 1,
                                                       camera.GetProjection(), camera.GetView(), XMMatrixIdentity()));
            grabX = projected.x;
            grabY = projected.y;
        }
        if (f >= 216 && f <= 220)
            pointer(grabX - .043f * (f - 216), grabY - .048f * (f - 216));
        mouse(216, 221);
        button(225, SDL_SCANCODE_B);
        button(274, SDL_SCANCODE_F4);
        button(277, SDL_SCANCODE_F4);
        button(280, SDL_SCANCODE_T);
        button(283, SDL_SCANCODE_P);
        button(291, SDL_SCANCODE_ESCAPE);
        button(296, SDL_SCANCODE_F3);
        if (f == 301 || f == 302)
            pointer(.37f + .11f * (f - 301), .09f);
        mouse(301, 303);
        button(304, SDL_SCANCODE_T);
        button(306, SDL_SCANCODE_F1);
        button(307, SDL_SCANCODE_E, 10);
        button(307, SDL_SCANCODE_X, 10);
        button(319, SDL_SCANCODE_ESCAPE);
        button(321, SDL_SCANCODE_G);
        button(378, SDL_SCANCODE_V);
        button(398, SDL_SCANCODE_V);
        button(400, SDL_SCANCODE_F1);
        if (f == 402)
        {
            SnowPath::Panel panel(path);
            pointer((panel.x + panel.effectX + .5f * panel.effectWidth) / panel.width,
                    (panel.y + panel.effectY + (GLINTS + .5f) * panel.lineHeight) / panel.height);
        }
        mouse(402, 403);
        mouse(404, 405);
        button(408, SDL_SCANCODE_ESCAPE);
        if (f == 410)
        {
            path.sim.wind = path.sim.fall = 0;
            path.sim.snowType = FRESH;
        }
        button(410, SDL_SCANCODE_N);
        button(453, SDL_SCANCODE_M);
        button(470, SDL_SCANCODE_M);
        button(503, SDL_SCANCODE_M);
        button(655, SDL_SCANCODE_F);
        // The refill test is over. Cancel the remaining forced flurry
        // before measuring the dry bank in the next test.
        if (f == 730)
            path.sim.fresh = 0;
        button(730, SDL_SCANCODE_TAB);
        button(732, SDL_SCANCODE_H);
        button(734, SDL_SCANCODE_M);
        button(735, SDL_SCANCODE_W, 65);
        button(822, SDL_SCANCODE_R);
        // Turn briefly beside a fresh edge, then keep the boots still
        // through the next measurement at 891. No reset in between.
        button(841, SDL_SCANCODE_D);
        // Accumulate at an accelerated rate without the F key. The ball
        // and boots are at rest and need not emit a new contact every tick.
        if ((f >= 892 && f <= 954) || (f >= 1008 && f <= 1073))
            path.sim.bury += .011f;
        button(956, SDL_SCANCODE_TAB);
        if (f == 956)
            path.sim.put(path.sim.ground.point(2.6f, .63f) + Vec(0, .27f, 0));
        button(1077, SDL_SCANCODE_T);
        button(1081, SDL_SCANCODE_ESCAPE);
        button(1087, SDL_SCANCODE_O);
        button(1125, SDL_SCANCODE_M);
        button(1130, SDL_SCANCODE_W, 3);
        button(1137, SDL_SCANCODE_LSHIFT, 3);
        button(1138, SDL_SCANCODE_O);
        button(1146, SDL_SCANCODE_LSHIFT, 3);
        button(1147, SDL_SCANCODE_B);
        button(1351, SDL_SCANCODE_K);
        button(1397, SDL_SCANCODE_R);
        button(1560, SDL_SCANCODE_K);
        button(1562, SDL_SCANCODE_LSHIFT, 26);
        button(1563, SDL_SCANCODE_D, 24);
    }

    void verify(const SnowPath& path)
    {
        auto& s = path.sim;
        if (path.frames >= 740 && path.frames <= 798)
        {
            checkFolds(path);
            if (path.frames % 2 == 0)
                checkTransport(path);
        }
        if (path.frames == 798 || path.frames == 819)
            checkSurface(path);
        if (path.frames == 840)
            beforePivot = path.walker.position;
        if (path.frames == 798 || path.frames == 819 || path.frames == 847 || path.frames == 891)
            checkCollapse(path);
        if (path.frames > 1147 && path.frames < 1340)
        {
            int clods = 0, mist = 0;
            for (const auto& a : s.particles)
            {
                if (a.source != PARTICLE_TWIG || a.age < 0)
                    continue;
                clods += a.type == 1;
                mist += a.type == 2;
            }
            peakTwigClods = std::max(peakTwigClods, clods);
            peakTwigMist = std::max(peakTwigMist, mist);
        }
        switch (path.frames)
        {
            case 4: {
                expect(path.snow.sphere.count > 1000 && path.scene->objects.GetCount() >= 12, "ball and hiker loaded");
                expect(path.snow.forest.copies > 0 && path.snow.farForest.copies > 0, "spruce LODs instanced");
                // Stock shader caches contain all material variants. Check the
                // actual scene and render path, independent of the cache.
                const auto& materials = path.scene->materials;
                bool cartoon = false;
                for (size_t i = 0; i < materials.GetCount(); ++i)
                    cartoon |= materials[i].shaderType == wi::scene::MaterialComponent::SHADERTYPE_CARTOON;
                expect(materials.GetCount() > 0 && !cartoon, "scene materials have no cartoon shading");
                expect(!path.getOutlineEnabled(), "outline pass disabled");
                expect(path.scene->meshes.GetComponent(path.native.surface)->deformBuffer.IsValid(),
                       "Wicked mesh deformation buffer");
                expect(path.snow.display.IsValid() && path.snow.display.desc.width == path.GetPhysicalWidth(),
                       "render target");
                break;
            }
            case 7:
                expect(s.preset == 1, "daylight");
                break;
            case 9:
                expect(s.landingCount == (s.nativeOnly ? 0u : 1u), "one clod returns to granular surface");
                break;
            case 12: {
                expect(path.help && !s.enabled[SCATTER], "disable a layer");
                wi::vector<uint8_t> data;
                bool ok = wi::helper::saveTextureToMemory(path.snow.mem[0], data);
                int size = path.snow.resolution;
                int x = int((3.21f / FIELD_SIZE + .5f) * size), z = int((-3.39f / FIELD_SIZE + .5f) * size);
                uint16_t bits = 0;
                if (ok)
                    memcpy(&bits, data.data() + 8 * (z * size + x), sizeof(bits));
                float h = wi::math::f16tof32(bits);
                expect(ok && (s.nativeOnly ? h == 0 : (h > .004f && h < .044f)), "deposit remains on GPU after impact");
                break;
            }
            case 17:
                expect(!path.help && s.enabled[SCATTER], "re-enable a layer");
                break;
            case 21:
                expect(path.shot == 2, "camera selection");
                break;
            case 25:
                expect(s.count > 0 && s.strokes.shapes[0].a.w < 0, "mouse footprint");
                break;
            case 33:
                expect(path.gesture == SnowPath::Gesture::stroke && s.count > 0, "brush drag");
                break;
            case 38:
                expect(depression(path, path.lastBoot, 1.1f * FIELD_SIZE / path.snow.resolution) > .018f,
                       "depression under clicked sole on GPU");
                break;
            case 43:
                expect(path.view.distance < 4, "zoom");
                break;
            case 48:
                expect(path.view.yaw > .2f, "orbit");
                break;
            case 54:
                expect(path.walker.active, "enter walk mode");
                break;
            case 69:
                expect(path.walker.speed > 2.65f, "sprint");
                break;
            case 85:
                expect(!path.walker.grounded && path.walker.above > .35f, "jump");
                break;
            case 123:
                expect(path.walker.grounded && path.walker.position.z > .2f, "land after jumping");
                expect(std::count_if(s.footfalls.begin(), s.footfalls.end(), [](auto& f) { return f.pressure > 1.5f; })
                           == 2,
                       "landing creates two impulses");
                break;
            case 137:
                expect(!path.walker.active, "leave walk mode");
                break;
            case 141:
                expect(s.fresh > .8f, "fresh snow");
                break;
            case 143:
                expect(s.preset == 3, "moonlight");
                break;
            case 151:
                expect(!s.touching && s.velocity.y < 0, "reset launch");
                break;
            case 205: {
                expect(s.touching && s.particles.size() > 500 && s.powderTime > 0, "powder burst");
                expect(s.support(s.pos).y < s.ground.height(s.pos) - .022f, "foot support follows packed track");
                wi::vector<uint8_t> data;
                bool ok = wi::helper::saveTextureToMemory(path.snow.mem[0], data);
                expect(ok && !data.empty(), "GPU snow readback");
                float low = 0, high = 0;
                for (size_t i = 0; i + 7 < data.size(); i += 8)
                {
                    uint16_t bits;
                    memcpy(&bits, data.data() + i, sizeof(bits));
                    float displacement = wi::math::f16tof32(bits);
                    if (!std::isfinite(displacement))
                    {
                        expect(false, "finite snow height");
                        break;
                    }
                    low = std::min(low, displacement);
                    high = std::max(high, displacement);
                }
                printf("Snow: GPU displacement %.3f to %.3f m\n", low, high);
                if (s.nativeOnly)
                {
                    expect(low < -.045f && low >= -.30f, "Wicked mesh compression");
                    expect(high >= 0 && high < .20f, "native displacement bounds");
                }
                else
                {
                    expect(low < -.15f && low >= -.38f, "compressed track");
                    expect(high > .02f && high < .20f, "displaced rim");
                }
                ok = wi::helper::saveTextureToMemory(path.snow.trails, data);
                expect(ok && std::any_of(data.begin(), data.end(), [](uint8_t b) { return b != 0; }),
                       "clod wakes on GPU");
                ok = wi::helper::saveTextureToMemory(path.snow.air[0], data);
                float peak = 0;
                for (size_t i = 6; i + 1 < data.size(); i += 8)
                {
                    uint16_t bits;
                    memcpy(&bits, data.data() + i, sizeof(bits));
                    float density = wi::math::f16tof32(bits);
                    if (!std::isfinite(density) || density < 0)
                    {
                        expect(false, "finite powder density");
                        break;
                    }
                    peak = std::max(peak, density);
                }
                expect(ok && peak > .05f && peak <= 8.f, "volumetric powder density");
                break;
            }
            case 218:
                expect(s.held, "pick the moving ball");
                break;
            case 222:
                expect(!s.held && length(s.velocity) > 1.1f, "release the ball");
                break;
            case 272:
                expect(branchesDown(s, 4) == s.canopy.crowns[4].end - s.canopy.crowns[4].first,
                       "a ball hitting the trunk shakes the whole canopy");
                break;
            case 275:
                expect(s.nativeOnly != path.options.native, "change deformation mode");
                break;
            case 278:
                expect(s.nativeOnly == path.options.native, "restore deformation mode");
                break;
            case 289:
                expect(path.tour && path.paused && path.tourTime < .08f, "pause tour");
                break;
            case 292:
                expect(!path.tour && path.loop, "return from tour");
                break;
            case 297:
                expect(path.stats, "HUD");
                break;
            case 303:
                expect(s.preset == -1, "drag the sun");
                break;
            case 307:
                expect(!path.tour && path.help, "effect controls take over from tour");
                break;
            case 318:
                expect(s.wind > 1, "wind");
                expect(s.fall > .27f, "increase snowfall");
                break;
            case 322:
                expect(!path.loop && s.pos.y - s.ground.height(s.pos) > 4, "drop from four metres");
                break;
            case 376:
                expect(s.plunge > .93f && s.impactVelocity.y < -8, "vertical impact");
                expect(s.particles.size() > 3000 && s.powderTime > 2, "drop ejects granular fans");
                break;
            case 377:
                startSlow = s.time;
                break;
            case 397:
                expect(path.slow && std::abs(s.time - startSlow - 5.f / 60) < .003f, "quarter speed");
                break;
            case 399:
                expect(!path.slow, "normal speed");
                break;
            case 403:
                expect(path.help && path.selected == GLINTS && !s.enabled[GLINTS], "click an effect");
                break;
            case 407:
                expect(s.enabled[GLINTS], "restore effect via mouse");
                checkSupply(s.ground);
                break;
            case 410: {
                expect(path.shot == 5 && !path.walker.active && !path.loop, "comparison trail");
                expect(s.count >= 10, "ten boot contacts on trail");
                auto sole = s.strokes.shapes[5].a;
                testStep = {sole.x, sole.y, sole.z};
                break;
            }
            case 448: {
                float depth = depression(path, testStep);
                expect(s.snowType == FRESH && depth > .02f && depth < .19f, "fresh boot on GPU");
                break;
            }
            case 466: {
                float depth = depression(path, testStep);
                expect(s.snowType == DEEP && (s.nativeOnly || (depth > .28f && depth < .55f)), "deep snow on GPU");
                checkCavity(path, testStep, false);
                break;
            }
            case 500: {
                float depth = depression(path, testStep);
                expect(s.snowType == PACKED && (s.nativeOnly || (depth > .008f && depth < .065f)),
                       "packed snow on GPU");
                break;
            }
            case 620:
                settled = depression(path, testStep);
                expect(s.snowType == FRESH && settled > .02f, "cycle back to fresh snow");
                break;
            case 651:
                expect(std::abs(settled - depression(path, testStep)) < .0005f, "calm dry snow retains the impression");
                checkPieces(path);
                break;
            case 659: {
                float depth = depression(path, testStep);
                expect(s.nativeOnly || (depth < settled - .005f && depth > .001f), "flurry fills in stages");
                break;
            }
            case 725:
                expect(depression(path, testStep) < .003f, "flurry covers an unoccupied footprint");
                checkCavity(path, testStep, true);
                break;
            case 750:
                expect(path.feetView && path.walker.active && s.snowType == DEEP,
                       "switch mantle and lower camera while walking");
                expect(path.walker.powder[0] + path.walker.powder[1] > .02f, "coating tracks animated soles");
                break;
            case 819:
                expect(path.walker.position.z > -1.42f, "walk out of the initial impressions");
                break;
            case 891:
                if (!s.nativeOnly)
                {
                    expect(!path.snow.mobileSteps, "no continued sliding at rest");
                    oldBall = s.pos;
                    testStep = path.walker.feet[0];
                    underBoot = depression(path, testStep, .035f);
                    underBall = depression(path, oldBall, .035f);
                    expect(underBoot > .26f && underBall > .13f, "load bearing contacts");
                }
                break;
            case 955:
                if (!s.nativeOnly)
                {
                    expect(depression(path, testStep, .035f) >= underBoot * .86f, "snow cannot fill a planted boot");
                    expect(depression(path, oldBall, .035f) >= underBall * .86f, "snow cannot fill a resting sphere");
                }
                break;
            case 1007:
                if (!s.nativeOnly)
                {
                    expect(depression(path, testStep, .035f) > .18f, "footprint revealed when stepping out");
                    expect(depression(path, oldBall, .035f) > .12f, "pocket revealed when lifting the ball");
                }
                break;
            case 1075:
                if (!s.nativeOnly)
                {
                    expect(depression(path, testStep, .035f) < .02f, "empty boot prints fill again");
                    expect(depression(path, oldBall, .035f) < .02f, "empty sphere pocket fills again");
                }
                break;
            case 1079:
                expect(path.tour && !s.nativeOnly && s.snowType == FRESH, "tour starts on fresh ground");
                break;
            case 1085:
                expect(!path.tour && s.nativeOnly == path.options.native && s.snowType == DEEP && path.feetView,
                       "tour restores mantle, camera and displacement mode");
                break;
            case 1123:
                expect(path.route == Route::orbit && path.walker.active && path.walker.position.z > -1.61f,
                       "start a guided walk");
                break;
            case 1126:
                expect(s.snowType == PACKED && path.route == Route::orbit && path.routeTime < .05f
                           && path.walker.position.z < -1.8f,
                       "replay on a new mantle");
                break;
            case 1136:
                expect(path.walker.active && path.route == Route::manual, "steering releases the guided camera");
                break;
            case 1144:
                expect(path.walker.active && path.route == Route::shade && path.walker.position.x > 1.5f,
                       "shift + O follows the shaded bend");
                break;
            case 1153:
                expect(path.route == Route::boughs && path.walker.active && !branchesDown(s, 4),
                       "shift + B approaches a loaded tree");
                break;
            case 1340:
                checkCanopy(path);
                break;
            case 1363:
                expect(path.walker.reach.age < .31f && branchesDown(s, 4) <= 5, "arm reaches before the shake");
                break;
            case 1383: {
                const auto& c = s.canopy.crowns[4];
                expect(branchesDown(s, 4) == c.end - c.first, "K shakes the whole tree within reach");
                bool delayed = false, airborne = false;
                for (auto& a : s.particles)
                {
                    if (a.source != PARTICLE_CROWN)
                        continue;
                    delayed |= a.age < 0;
                    airborne |= a.age > 0;
                }
                expect(delayed && airborne, "the release spreads to upper branches with a delay");
                break;
            }
            case 1404:
                expect(!branchesDown(s, 4), "reset replaces snow on shaken branches");
                break;
            case 1562:
                expect(path.walker.reach.age < .31f, "a second reach starts on a refilled tree");
                break;
            case lengthFrames:
                expect(path.route == Route::manual && s.handhold(path.walker.position).tree != 4
                           && branchesDown(s, 4) <= 5,
                       "stepping out of reach cancels the shake");
                checkReload(s);
                printf("Snow: %d checks, %d failed\n", checks, failures);
                break;
        }
    }
#else
    void feed(SnowPath&) {}

    void verify(const SnowPath&) { failures = 1; }
#endif
};
} // namespace snow
