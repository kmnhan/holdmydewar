//! Embree traverses conservative boxes. Only the original double-precision
//! intersection can select a face, set a distance or supply barycentric weights.
use super::{Bounds, Hit, Native, Object, Primitive, Ray, Site, V};
use anyhow::{ensure, Context, Result};
use holdmydewar_embree::{Bounds as Box32, Scene};

// Center and scale all coordinates before rounding. Mesh coordinates have
// magnitude <= 1 per axis. For origins within 4 and unit directions a hit
// is at most 5*sqrt(3) units away. Cover rounding of the origin, direction,
// box and slab intersections, including near-parallel and zero-width slabs.
const PAD: f32 = 32. * f32::EPSILON;

pub(super) struct Accelerator {
    scene: Scene,
    analytic: Native,
    center: V,
    scale: f64,
}

impl Accelerator {
    pub fn build(objects: &[Object]) -> Result<Self> {
        let mut bounds = Bounds::new();
        for (shape, _) in objects {
            if let Primitive::Mesh(mesh) = shape {
                let b = mesh.bounds();
                bounds.extend(b.lo);
                bounds.extend(b.hi);
            }
        }
        let center = 0.5 * bounds.lo + 0.5 * bounds.hi;
        let scale = (bounds.hi - center).amax().recip();
        ensure!(
            scale.is_normal(),
            "mesh coordinates exceed the Embree search range"
        );
        let mut groups = Vec::new();
        for (i, (shape, _)) in objects.iter().enumerate() {
            if let Primitive::Mesh(mesh) = shape {
                let boxes = mesh
                    .triangle_bounds()
                    .map(|(lo, hi)| Box32 {
                        lower: ((lo - center) * scale).map(|v| v as f32 - PAD).into(),
                        upper: ((hi - center) * scale).map(|v| v as f32 + PAD).into(),
                    })
                    .collect();
                groups.push((u32::try_from(i)?, boxes));
            }
        }
        let scene = Scene::new(groups, rayon::current_num_threads())
            .context("could not build the robust Embree scene")?;
        Ok(Self {
            scene,
            analytic: Native::build(objects, |shape| !matches!(shape, Primitive::Mesh(_))),
            center,
            scale,
        })
    }

    #[inline]
    pub fn nearest<P: Site>(&self, ray: &Ray, objects: &[Object]) -> Result<Option<Hit<P>>, ()> {
        let origin = (ray.origin - self.center) * self.scale;
        if origin.amax() > 4. || !(0.99..=1.01).contains(&ray.dir.norm_squared()) {
            return Err(());
        }
        let mut hit = self.analytic.nearest(ray, objects);
        let mut best = hit.map_or(f64::INFINITY, |h| h.1);
        let mut tied = false;
        let limit = |t: f64| (t * self.scale) as f32 + PAD;
        let ok = self.scene.trace(
            origin.cast::<f32>().into(),
            ray.dir.cast::<f32>().into(),
            limit(best),
            |i, j| {
                let Primitive::Mesh(mesh) = &objects[i].0 else {
                    unreachable!()
                };
                if let Some((t, n, site)) = mesh.candidate(j, ray, best.next_up()) {
                    // Coincident faces can have different coatings. Preserve
                    // the native tree's visitation order for an exact tie.
                    tied = t == best;
                    hit = Some((i, t, n, site));
                    best = t;
                    return limit(t);
                }
                f32::INFINITY
            },
        );
        if !ok || tied {
            return Err(());
        }
        Ok(hit)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rays::{mesh::Mesh, Finish};

    #[derive(Clone, Copy, Debug, Default, PartialEq)]
    struct Point(usize, f64, f64);

    impl Site for Point {
        fn on_face(face: usize, u: f64, v: f64) -> Self {
            Self(face, u, v)
        }
    }

    fn mesh(faces: &[[[f64; 3]; 3]]) -> Object {
        (
            Primitive::Mesh(Mesh::triangles(faces).unwrap()),
            [Finish {
                source: 0,
                epsilon: 1.,
                specular: 0.,
            }; 2],
        )
    }

    fn at(x: f64) -> Ray {
        Ray {
            origin: V::new(x, 0., 0.),
            dir: V::z(),
            min: 1e-8,
        }
    }

    #[test]
    fn parallel_planes_resolve_sub_float_gaps_and_exclude_the_launch_plane() {
        let plane = |z| [[-1., -1., z], [1., -1., z], [0., 1., z]];
        let dz = 2.0_f64.powi(-38);
        let objects = [mesh(&[plane(1. + dz)]), mesh(&[plane(1e-8), plane(1.)])];
        let scene = Accelerator::build(&objects).unwrap();
        let ray = at(0.);
        assert_eq!(
            scene.nearest::<Point>(&ray, &objects).unwrap(),
            Some((1, 1., V::z(), Point(1, 0.25, 0.5)))
        );
        let from_plane = Ray { min: 1., ..ray };
        assert_eq!(
            scene.nearest::<Point>(&from_plane, &objects).unwrap(),
            Some((0, 1. + dz, V::z(), Point(0, 0.25, 0.5)))
        );
        assert_eq!(scene.nearest::<Point>(&at(1.5), &objects).unwrap(), None);
    }

    #[test]
    fn a_narrow_slit_resolves_both_sides_of_an_edge() {
        let edge = 0.5;
        let width = 2.0_f64.powi(-35);
        let left = [[-1., -1., 1.], [edge, -1., 1.], [edge, 1., 1.]];
        let right = [
            [edge + width, -1., 1.],
            [2., -1., 1.],
            [edge + width, 1., 1.],
        ];
        let back = [[-2., -2., 2.], [3., -2., 2.], [0., 2., 2.]];
        // Extra faces ensure that traversal must cross more than one leaf.
        let mut faces = vec![left, right];
        for k in 0..30 {
            faces.push(left.map(|[x, y, z]| [x, y + 2. + k as f64, z]));
        }
        let objects = [mesh(&faces), mesh(&[back])];
        let scene = Accelerator::build(&objects).unwrap();
        let native = Native::build(&objects, |_| true);
        for (x, id, distance) in [
            (edge - width, 0, 1.),
            (edge, 0, 1.),
            (edge + width * 0.5, 1, 2.),
            (edge + width * 2., 0, 1.),
        ] {
            let ray = at(x);
            let h = scene.nearest::<Point>(&ray, &objects).unwrap().unwrap();
            assert_eq!((h.0, h.1), (id, distance));
            assert_eq!(Some(h), native.nearest::<Point>(&ray, &objects));
        }
    }

    #[test]
    fn duplicate_faces_and_distant_origins_repeat_the_native_search() {
        let face = [[-1., -1., 1.], [1., -1., 1.], [0., 1., 1.]];
        let objects = [mesh(&[face, [face[2], face[1], face[0]]])];
        let index = super::super::Index {
            native: Native::build(&objects, |_| true),
            accelerated: Some(Accelerator::build(&objects).unwrap()),
        };
        let scene = index.accelerated.as_ref().unwrap();
        let distant = Ray {
            origin: V::new(0., 0., -1e8),
            ..at(0.)
        };
        for ray in [at(0.), distant] {
            assert!(scene.nearest::<Point>(&ray, &objects).is_err());
            let expected = index.native.nearest::<Point>(&ray, &objects);
            assert_eq!(expected.unwrap().3 .0, 0);
            assert_eq!(index.nearest::<Point>(&ray, &objects), expected);
        }
    }
}
