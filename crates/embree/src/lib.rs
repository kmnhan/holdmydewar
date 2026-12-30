//! Synchronous single-ray traversal of conservative bounds in Embree.
//! The caller supplies the intersection test and owns the resulting hit.
use std::any::Any;
use std::ffi::{c_char, c_void, CString};
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
use std::ptr::NonNull;

#[repr(C)]
pub struct Bounds {
    pub lower: [f32; 3],
    pub upper: [f32; 3],
}

#[repr(C)]
struct Group {
    id: u32,
    count: u32,
    boxes: *const Bounds,
}

type Visit = unsafe extern "C" fn(*mut c_void, u32, u32) -> f32;

unsafe extern "C" {
    fn hmd_build(groups: *const Group, count: usize, config: *const c_char) -> *mut c_void;
    fn hmd_release(scene: *mut c_void);
    fn hmd_trace(
        scene: *mut c_void,
        origin: *const f32,
        direction: *const f32,
        far: f32,
        visit: Visit,
        data: *mut c_void,
    ) -> bool;
}

/// Immutable after commit. Each geometry has a stable ID and a slice of bounds.
pub struct Scene {
    handle: NonNull<c_void>,
    _groups: Vec<(u32, Vec<Bounds>)>,
}

// SAFETY: Embree supports concurrent queries on a committed scene. The backing
// bounds remain owned and immutable until after the final scene release.
unsafe impl Sync for Scene {}
// SAFETY: Embree device and scene handles may be released on any thread.
unsafe impl Send for Scene {}

impl Drop for Scene {
    fn drop(&mut self) {
        // SAFETY: This is the sole owner. No queries can outlive their borrow.
        unsafe { hmd_release(self.handle.as_ptr()) };
    }
}

struct Query<F> {
    visit: F,
    panic: Option<Box<dyn Any + Send>>,
}

unsafe extern "C" fn visit<F: FnMut(usize, usize) -> f32>(
    data: *mut c_void,
    id: u32,
    primitive: u32,
) -> f32 {
    // SAFETY: hmd_trace calls this synchronously on the submitting thread with
    // the same Query<F>. The callback and pointer never escape the call.
    let query = unsafe { &mut *data.cast::<Query<F>>() };
    if query.panic.is_none() {
        match catch_unwind(AssertUnwindSafe(|| {
            (query.visit)(id as usize, primitive as usize)
        })) {
            Ok(limit) => return limit,
            Err(payload) => query.panic = Some(payload),
        }
    }
    f32::INFINITY
}

impl Scene {
    pub fn new(groups: Vec<(u32, Vec<Bounds>)>, threads: usize) -> Option<Self> {
        let mut desc = Vec::with_capacity(groups.len());
        for (id, boxes) in &groups {
            if boxes.is_empty() || *id == u32::MAX {
                return None;
            }
            desc.push(Group {
                id: *id,
                count: boxes.len().try_into().ok()?,
                boxes: boxes.as_ptr(),
            });
        }
        let config = CString::new(format!("threads={threads},set_affinity=0")).ok()?;
        // SAFETY: The C++ bridge copies the descriptors during construction.
        // Each pointer addresses count initialized Bounds retained by Scene.
        let handle =
            NonNull::new(unsafe { hmd_build(desc.as_ptr(), desc.len(), config.as_ptr()) })?;
        Some(Self {
            handle,
            _groups: groups,
        })
    }

    /// Visit possible hits, returning the new upper distance bound after each.
    /// A false return means that the caller must repeat the search.
    #[inline]
    pub fn trace<F: FnMut(usize, usize) -> f32>(
        &self,
        origin: [f32; 3],
        direction: [f32; 3],
        far: f32,
        visitor: F,
    ) -> bool {
        let mut query = Query {
            visit: visitor,
            panic: None,
        };
        // SAFETY: The scene is immutable. Both three-element arrays and the
        // exclusively borrowed callback are live throughout the synchronous call.
        let ok = unsafe {
            hmd_trace(
                self.handle.as_ptr(),
                origin.as_ptr(),
                direction.as_ptr(),
                far,
                visit::<F>,
                std::ptr::from_mut(&mut query).cast(),
            )
        };
        if let Some(payload) = query.panic {
            resume_unwind(payload);
        }
        ok
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn committed_scene_visits_a_box_and_propagates_panics_after_traversal() {
        let bounds = Bounds {
            lower: [-1., -1., 1.],
            upper: [1., 1., 2.],
        };
        let scene = Scene::new(vec![(7, vec![bounds])], 1).unwrap();
        let ray = [0., 0., 1.];
        let mut seen = vec![];
        assert!(scene.trace([0.; 3], ray, 3., |i, j| {
            seen.push((i, j));
            2.
        }));
        assert_eq!(seen, [(7, 0)]);
        // A leaf may also contain nonintersecting boxes.
        assert!(scene.trace([2., 0., 0.], ray, 3., |_, _| f32::INFINITY));
        let panic = catch_unwind(|| scene.trace([0.; 3], ray, 3., |_, _| panic!("visitor")));
        assert!(panic.is_err());
    }
}
