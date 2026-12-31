// CPU / GPU contract. Coordinates use Wicked's left-handed Y-up convention, in metres.
#pragma once
#include "shaders/ShaderInterop.h"

#define FIELD_SIZE 18.0f
#define LAND_SIZE 128.0f
#define STAMP_CAPACITY 64
#define LANDING_CAPACITY 512
#define CLOD_CAPACITY 3072
#define CLOD_SHAPES 20
#define CLOD_VERTICES 642
#define CLOD_COARSE_INDICES 960
#define TREE_COUNT 19
#define NATIVE_CELLS 384
#define AIR_WIDTH 168
#define AIR_HEIGHT 76

#define SKYLIGHT 0
#define DRIFTS 1
#define COVER 2
#define DEFORM 3
#define SCATTER 4
#define GRAIN 5
#define GLINTS 6
#define POWDER 7
#define FLAKES 8
#define STREAM 9
#define REFILL 10
#define HALO 11
#define LAYER_COUNT 12

// Shared by the CPU integrator, the sprite pass and volumetric deposition.
#define PARTICLE_GROUND 0
#define PARTICLE_CROWN 1
#define PARTICLE_TWIG 2
struct SnowParticle
{
    float3 pos;
    float size;
    float3 velocity;
    float age;
    float life, seed, type, source;
};
// New fragments start sheared from a lip, attached to a bank, or ejected.
// Their shell joins the bed during the fold or at landing. The largest
// retain a smaller cohesive core that can be dislodged by a later impact.
#define CLOD_RAVEL -5 // loose chip looking for the fresh inner face
#define CLOD_SHOULDER -4
#define CLOD_LIP -3
#define CLOD_BANK -2
#define CLOD_EJECTED -1
#define CLOD_FALLING 0
#define CLOD_LANDED 1
#define CLOD_EMBEDDED 2
#define CLOD_ATTACHED 3 // still bonded to a broken lip, deposits once like CLOD_LANDED
#define CLOD_LIFTING 4 // folds outwards while rising with the bank
struct SnowClod
{
    float3 pos;
    float radius;
    // Before release, CLOD_RAVEL uses XZ for the inward direction and Y
    // for the break site (negative outer, zero inner, positive boot).
    float3 velocity;
    float seed;
    float roll, cover, embed, state;
    // Signed offset along the rim, original radius, shared seed, local failure.
    // The members of a slab can occupy opposite ends of the ring buffer.
    // A loose chip instead stores its negative radius in Y and the
    // elapsed sliding time in W.
    float4 bond;
    // Tangent in world XZ and distances to the two break faces (0 = uncut).
    float4 seam;
};
struct Stamp
{
    float4 a; // start position and radius, -2/-1 for boots, -3-radius for shins
    float4 b; // end position and pile strength, or boot (lateral slope, loose fraction, forward slope, yaw)
};
CBUFFER(SnowFrame, 3)
{
    float4x4 viewProjection;
    float4x4 lightMatrix;
    float4 eyeTime;
    float4 forwardDt;
    float4 rightTan;
    float4 upTan;
    float4 viewport;       // resolution and reciprocal
    float4 sunDir;         // w = exposure
    float4 sunlight;       // w = night
    float4 skyLight;       // w = overcast
    float4 horizon;        // w = haze
    float4 zenith;
    float4 ball;           // centre, radius
    float4 spin;           // orientation quaternion
    float4 motion;         // world-space velocity and speed
    float4 weather;        // wind, snowfall, wind integral, fresh snowfall
    float4 lens;           // focal distance, aperture, sun uv
    float4 field;          // resolution, inverse resolution, pitch, bury amount
    float4 focus;          // grid centre, clear ball cover, clear field
    float4 airOrigin;      // volume origin and pitch
    float4 airShift;       // shift from last frame, turbulence
    float4 wake;           // velocity, live particle count
    float4 impact;         // first point of contact, time since impact
    float4 incoming;       // pre-impact velocity, normalized vertical impulse
    float4 layers[3];
    float4 treeState[TREE_COUNT]; // coverage, time after impact, x, z
    float4 walker;         // position, 1 + jump height when active
    float4 walkFeet;
    float4 wading;         // travel direction XZ, speed through fresh snow, leading leg (-1 left, +1 right)
    float4 bootSource[4];  // contact position and pressure
    float4 bootMotion[4];  // boot heading and age in seconds
    float4 mantle;         // available depth, resistance, deep wading, gait
    float4 bootCover;      // coating heights above each sole, then sole heights
    float4x4 legSpace[6];  // world to boot, gaiter, thigh. Left then right
    float4 fragments;      // number of slots, first new slot, new slots, last count
    float4 stampInfo;      // count, extra close-up rings, native only, quality
    float4 bedMotion;      // substep, clear mobile snow, cell size, maximum speed
    float4 revealRing;     // xz centre, sweep radius and layer index
};
CBUFFER(Contacts, 4)
{
    Stamp shapes[STAMP_CAPACITY];
};
CBUFFER(SnowLandings, 5)
{
    float4 landings[LANDING_CAPACITY]; // world xz, radius, incoming speed
};
