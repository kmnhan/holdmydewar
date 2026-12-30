// Keep Embree's configurable ray and context layouts on the C++ side.
#include <embree4/rtcore.h>
#include <memory>
#include <new>

namespace {
struct Box {
    float lower[3], upper[3];
};

struct Group {
    unsigned id, count;
    const Box* boxes;
};

void bounds(const RTCBoundsFunctionArguments* args) {
    const auto& box = static_cast<const Box*>(args->geometryUserPtr)[args->primID];
    *args->bounds_o = {box.lower[0], box.lower[1], box.lower[2], 0,
                       box.upper[0], box.upper[1], box.upper[2], 0};
}

using Visit = float (*)(void*, unsigned, unsigned);
struct Query {
    RTCRayQueryContext context;
    Visit visit;
    void* data;
    bool valid;
};

void intersect(const RTCIntersectFunctionNArguments* args) {
    auto& query = *reinterpret_cast<Query*>(args->context);
    if (args->N != 1) {
        query.valid = false;
        return;
    }
    if (!args->valid[0]) return;

    // The double-precision result stays in the caller. Only the conservative
    // search distance is returned to Embree for pruning subsequent branches.
    auto& ray = *reinterpret_cast<RTCRayHit*>(args->rayhit);
    float limit = query.visit(query.data, args->geomID, args->primID);
    if (limit > 0 && limit < ray.ray.tfar) {
        ray.ray.tfar = limit;
        ray.hit = {};
        ray.hit.geomID = args->geomID;
        ray.hit.primID = args->primID;
        ray.hit.instID[0] = RTC_INVALID_GEOMETRY_ID;
    }
}

struct Scene {
    RTCDevice device = nullptr;
    RTCScene scene = nullptr;

    ~Scene() {
        if (scene) rtcReleaseScene(scene);
        if (device) rtcReleaseDevice(device);
    }
};
} // namespace

extern "C" Scene* hmd_build(const Group* groups, size_t n, const char* config) {
    std::unique_ptr<Scene> s(new (std::nothrow) Scene);
    if (!s) return nullptr;
    s->device = rtcNewDevice(config);
    if (!s->device) return nullptr;
    s->scene = rtcNewScene(s->device);
    if (!s->scene) return nullptr;
    rtcSetSceneFlags(s->scene, RTC_SCENE_FLAG_ROBUST);
    for (size_t i = 0; i < n; ++i) {
        RTCGeometry g = rtcNewGeometry(s->device, RTC_GEOMETRY_TYPE_USER);
        if (!g) return nullptr;
        rtcSetGeometryUserPrimitiveCount(g, groups[i].count);
        // The CPU builder obtains geometryUserPtr from the geometry itself.
        rtcSetGeometryUserData(g, const_cast<Box*>(groups[i].boxes));
        rtcSetGeometryBoundsFunction(g, bounds, nullptr);
        rtcSetGeometryIntersectFunction(g, intersect);
        rtcCommitGeometry(g);
        rtcAttachGeometryByID(s->scene, g, groups[i].id);
        rtcReleaseGeometry(g);
        if (rtcGetDeviceError(s->device) != RTC_ERROR_NONE) return nullptr;
    }
    rtcCommitScene(s->scene);
    if (rtcGetDeviceError(s->device) != RTC_ERROR_NONE ||
        !(rtcGetSceneFlags(s->scene) & RTC_SCENE_FLAG_ROBUST)) return nullptr;
    return s.release();
}

extern "C" void hmd_release(Scene* s) {
    delete s;
}

extern "C" bool hmd_trace(const Scene* s, const float* origin, const float* dir,
                          float far, Visit visit, void* data) {
    Query query = {};
    rtcInitRayQueryContext(&query.context);
    query.visit = visit;
    query.data = data;
    query.valid = true;
    RTCIntersectArguments args;
    rtcInitIntersectArguments(&args);
    args.context = &query.context;
    RTCRayHit r = {};
    r.ray.org_x = origin[0];
    r.ray.org_y = origin[1];
    r.ray.org_z = origin[2];
    r.ray.dir_x = dir[0];
    r.ray.dir_y = dir[1];
    r.ray.dir_z = dir[2];
    r.ray.tfar = far;
    r.ray.mask = ~0u;
    r.hit.geomID = RTC_INVALID_GEOMETRY_ID;
    rtcIntersect1(s->scene, &r, &args);
    return query.valid && rtcGetDeviceError(s->device) == RTC_ERROR_NONE;
}
