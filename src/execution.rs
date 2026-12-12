//! Selects between sequential and Rayon execution for geometric operations.
//!
//! Queries and in-place transformations share the `dispatch!` macro.
//! [`Transform`] carries an affine operation and its arguments through either
//! execution path.

use crate::Transformation;

/// Selects the Rayon expression only when the feature and runtime preference are both enabled.
macro_rules! dispatch {
    ($in_parallel:expr, $serial:expr, $parallel:expr $(,)?) => {{
        #[cfg(feature = "rayon")]
        {
            if $in_parallel { $parallel } else { $serial }
        }
        #[cfg(not(feature = "rayon"))]
        {
            let _ = $in_parallel;
            $serial
        }
    }};
}

pub(crate) use dispatch;

macro_rules! impl_transformation {
    ($geometry:ty) => {
        impl crate::Transformation for $geometry {
            fn translate(&mut self, shift: [f64; 2]) {
                crate::private::Sealed::transform(
                    self,
                    crate::execution::Transform::Translate(shift),
                    false,
                );
            }

            fn rotate(&mut self, center: [f64; 2], angle: f64) {
                crate::private::Sealed::transform(
                    self,
                    crate::execution::Transform::Rotate(center, angle),
                    false,
                );
            }

            fn scale(&mut self, factor: f64) {
                crate::private::Sealed::transform(
                    self,
                    crate::execution::Transform::Scale(factor),
                    false,
                );
            }

            fn line_reflection(&mut self, start: [f64; 2], stop: [f64; 2]) {
                crate::private::Sealed::transform(
                    self,
                    crate::execution::Transform::LineReflection(start, stop),
                    false,
                );
            }
        }
    };
}

pub(crate) use impl_transformation;

/// Carries an affine transformation and its arguments through serial and parallel execution.
///
/// This enum is declared `pub` because it appears in the signature of
/// [`crate::private::Sealed::transform`], a method on a public trait in an
/// internal module. The private `execution` module keeps the enum out of the
/// public API.
#[derive(Clone, Copy)]
pub enum Transform {
    Translate([f64; 2]),
    Rotate([f64; 2], f64),
    Scale(f64),
    LineReflection([f64; 2], [f64; 2]),
}

impl Transform {
    pub(crate) fn apply(self, object: &mut (impl Transformation + ?Sized)) {
        match self {
            Self::Translate(shift) => object.translate(shift),
            Self::Rotate(center, angle) => object.rotate(center, angle),
            Self::Scale(factor) => object.scale(factor),
            Self::LineReflection(start, stop) => object.line_reflection(start, stop),
        }
    }
}
