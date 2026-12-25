//! Deterministic `f64` 3D geometry primitives, orthonormal frames, rays, and BVH acceleration.

use serde::{Deserialize, Serialize};
use std::ops::{Add, Div, Mul, Neg, Sub};

/// 3D Cartesian vector in `f64` (right-handed, meters for scene geometry).
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    pub const ZERO: Self = Self {
        x: 0.0,
        y: 0.0,
        z: 0.0,
    };
    pub const X: Self = Self {
        x: 1.0,
        y: 0.0,
        z: 0.0,
    };
    pub const Y: Self = Self {
        x: 0.0,
        y: 1.0,
        z: 0.0,
    };
    pub const Z: Self = Self {
        x: 0.0,
        y: 0.0,
        z: 1.0,
    };

    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    pub fn dot(self, rhs: Self) -> f64 {
        self.x * rhs.x + self.y * rhs.y + self.z * rhs.z
    }

    pub fn cross(self, rhs: Self) -> Self {
        Self {
            x: self.y * rhs.z - self.z * rhs.y,
            y: self.z * rhs.x - self.x * rhs.z,
            z: self.x * rhs.y - self.y * rhs.x,
        }
    }

    pub fn length_sq(self) -> f64 {
        self.dot(self)
    }

    pub fn length(self) -> f64 {
        self.length_sq().sqrt()
    }

    pub fn normalized(self) -> Self {
        let len = self.length();
        if len > 0.0 {
            self / len
        } else {
            Self::ZERO
        }
    }

    pub fn min(self, rhs: Self) -> Self {
        Self::new(self.x.min(rhs.x), self.y.min(rhs.y), self.z.min(rhs.z))
    }

    pub fn max(self, rhs: Self) -> Self {
        Self::new(self.x.max(rhs.x), self.y.max(rhs.y), self.z.max(rhs.z))
    }

    pub fn component(self, axis: usize) -> f64 {
        match axis {
            0 => self.x,
            1 => self.y,
            _ => self.z,
        }
    }

    /// Construct a deterministic right-handed orthonormal basis `(u, v, n)` from unit normal `n`.
    pub fn orthonormal_basis(self) -> (Self, Self) {
        let n = self.normalized();
        let helper = if n.z.abs() < 0.9 { Self::Z } else { Self::X };
        let u = helper.cross(n).normalized();
        let v = n.cross(u);
        (u, v)
    }
}

impl Add for Vec3 {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.x + rhs.x, self.y + rhs.y, self.z + rhs.z)
    }
}

impl Sub for Vec3 {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl Neg for Vec3 {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.x, -self.y, -self.z)
    }
}

impl Mul<f64> for Vec3 {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self {
        Self::new(self.x * rhs, self.y * rhs, self.z * rhs)
    }
}

impl Mul<Vec3> for f64 {
    type Output = Vec3;
    fn mul(self, rhs: Vec3) -> Vec3 {
        rhs * self
    }
}

impl Div<f64> for Vec3 {
    type Output = Self;
    fn div(self, rhs: f64) -> Self {
        Self::new(self.x / rhs, self.y / rhs, self.z / rhs)
    }
}

/// 3D ray with unit direction and valid parametric interval `[t_min, t_max]`.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Ray {
    pub origin: Vec3,
    pub direction: Vec3,
    pub t_min: f64,
    pub t_max: f64,
}

impl Ray {
    pub fn new(origin: Vec3, direction: Vec3) -> Self {
        Self {
            origin,
            direction: direction.normalized(),
            t_min: 1e-6,
            t_max: f64::INFINITY,
        }
    }

    pub fn at(&self, t: f64) -> Vec3 {
        self.origin + self.direction * t
    }
}

/// Axis-aligned bounding box for BVH acceleration.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Aabb {
    pub min: Vec3,
    pub max: Vec3,
}

impl Aabb {
    pub fn empty() -> Self {
        Self {
            min: Vec3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
            max: Vec3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
        }
    }

    pub fn new(min: Vec3, max: Vec3) -> Self {
        Self { min, max }
    }

    pub fn union(self, other: Self) -> Self {
        Self {
            min: self.min.min(other.min),
            max: self.max.max(other.max),
        }
    }

    pub fn expand_point(self, p: Vec3) -> Self {
        Self {
            min: self.min.min(p),
            max: self.max.max(p),
        }
    }

    pub fn centroid(&self) -> Vec3 {
        (self.min + self.max) * 0.5
    }

    pub fn longest_axis(&self) -> usize {
        let ext = self.max - self.min;
        if ext.x >= ext.y && ext.x >= ext.z {
            0
        } else if ext.y >= ext.z {
            1
        } else {
            2
        }
    }

    /// Slab intersection test returning `true` if `ray` overlaps `[t_min, t_max]`.
    pub fn hit(&self, ray: &Ray, mut t_min: f64, mut t_max: f64) -> bool {
        for axis in 0..3 {
            let dir = ray.direction.component(axis);
            let orig = ray.origin.component(axis);
            let bmin = self.min.component(axis);
            let bmax = self.max.component(axis);
            if dir.abs() < 1e-15 {
                if orig < bmin || orig > bmax {
                    return false;
                }
            } else {
                let inv_d = 1.0 / dir;
                let mut t0 = (bmin - orig) * inv_d;
                let mut t1 = (bmax - orig) * inv_d;
                if inv_d < 0.0 {
                    std::mem::swap(&mut t0, &mut t1);
                }
                t_min = t_min.max(t0);
                t_max = t_max.min(t1);
                if t_max < t_min {
                    return false;
                }
            }
        }
        true
    }
}

/// Flat median-split BVH indexing primitive IDs.
#[derive(Debug, Clone)]
pub struct Bvh {
    nodes: Vec<BvhNode>,
    prim_indices: Vec<usize>,
}

#[derive(Debug, Clone)]
enum BvhNode {
    Leaf {
        bounds: Aabb,
        start: usize,
        count: usize,
    },
    Internal {
        bounds: Aabb,
        left: usize,
        right: usize,
    },
}

impl Bvh {
    pub fn build(prim_bounds: &[Aabb]) -> Self {
        let mut prim_indices: Vec<usize> = (0..prim_bounds.len()).collect();
        let mut nodes = Vec::new();
        if !prim_indices.is_empty() {
            let len = prim_indices.len();
            Self::build_recursive(prim_bounds, &mut prim_indices, &mut nodes, 0, len);
        }
        Self {
            nodes,
            prim_indices,
        }
    }

    fn build_recursive(
        prim_bounds: &[Aabb],
        indices: &mut [usize],
        nodes: &mut Vec<BvhNode>,
        start: usize,
        end: usize,
    ) -> usize {
        let mut bounds = Aabb::empty();
        let mut centroid_bounds = Aabb::empty();
        for &idx in &indices[start..end] {
            bounds = bounds.union(prim_bounds[idx]);
            centroid_bounds = centroid_bounds.expand_point(prim_bounds[idx].centroid());
        }
        let count = end - start;
        let node_idx = nodes.len();
        if count <= 2 {
            nodes.push(BvhNode::Leaf {
                bounds,
                start,
                count,
            });
            return node_idx;
        }
        let axis = centroid_bounds.longest_axis();
        indices[start..end].sort_by(|&a, &b| {
            let ca = prim_bounds[a].centroid().component(axis);
            let cb = prim_bounds[b].centroid().component(axis);
            ca.total_cmp(&cb)
        });
        let mid = start + count / 2;
        nodes.push(BvhNode::Leaf {
            bounds,
            start: 0,
            count: 0,
        }); // placeholder
        let left = Self::build_recursive(prim_bounds, indices, nodes, start, mid);
        let right = Self::build_recursive(prim_bounds, indices, nodes, mid, end);
        nodes[node_idx] = BvhNode::Internal {
            bounds,
            left,
            right,
        };
        node_idx
    }

    /// Traverse the BVH, calling `test_prim(prim_idx, current_t_max) -> Option<f64>` on candidates.
    pub fn traverse<F>(&self, ray: &Ray, mut test_prim: F)
    where
        F: FnMut(usize, f64) -> Option<f64>,
    {
        if self.nodes.is_empty() {
            return;
        }
        let mut stack = vec![0usize];
        let mut t_max = ray.t_max;
        while let Some(node_idx) = stack.pop() {
            match self.nodes[node_idx] {
                BvhNode::Leaf {
                    bounds,
                    start,
                    count,
                } => {
                    if !bounds.hit(ray, ray.t_min, t_max) {
                        continue;
                    }
                    for &prim_idx in &self.prim_indices[start..start + count] {
                        if let Some(t_hit) = test_prim(prim_idx, t_max) {
                            if t_hit < t_max {
                                t_max = t_hit;
                            }
                        }
                    }
                }
                BvhNode::Internal {
                    bounds,
                    left,
                    right,
                } => {
                    if !bounds.hit(ray, ray.t_min, t_max) {
                        continue;
                    }
                    stack.push(right);
                    stack.push(left);
                }
            }
        }
    }
}
