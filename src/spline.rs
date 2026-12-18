//! Definition of the higher level `Spline` object.

use crate::{Accelerator, BuildInterpolator, Domain1dError, Interpolation, InterpolationError};

/// 1D Higher level interface.
///
/// A Spline owns the data it is constructed with, and provides the same evaluation methods as the
/// lower-level Interpolator object, without needing to provide the data arrays in every call.
#[doc(alias = "gsl_spline")]
#[derive(Clone)]
pub struct Spline {
    /// The lower-level [`Interpolation`] object.
    interpolator: Box<dyn Interpolation>,
    /// The owned x data.
    xa: Box<[f64]>,
    /// The owned y data.
    ya: Box<[f64]>,
}

impl Spline {
    /// Constructs a `Spline` of type `T` from the `xa`, `ya` arrays.
    ///
    /// # Example
    /// ```
    /// # use rsl_interpolation::*;
    /// # fn main() -> Result<(), InterpolationError>{
    /// let mut acc = Accelerator::new();
    ///
    /// let xa = [0.0, 1.0, 2.0, 3.0, 4.0];
    /// let ya = [0.0, 2.0, 4.0, 6.0, 8.0];
    ///
    /// let spline = Spline::build::<CubicInterpolator>(&xa, &ya)?;
    /// # Ok(())
    /// # }
    /// ```
    ///
    /// # Errors
    ///
    /// Returns an [`InterpolationError`] if `T::build` fails. See implementor's documentation for
    /// possible errors.
    #[doc(alias = "gsl_spline_init")]
    pub fn build<T: BuildInterpolator + Clone>(
        xa: &[f64],
        ya: &[f64],
    ) -> Result<Self, InterpolationError> {
        let interp = T::build(xa, ya)?;
        Ok(Self::from_interpolator(interp, xa, ya))
    }

    /// Constructs a `Spline` from an Interpolator and its `xa`, `ya` arrays.
    ///
    /// # Example
    /// ```
    /// # use rsl_interpolation::*;
    /// # fn main() -> Result<(), InterpolationError>{
    /// let mut acc = Accelerator::new();
    ///
    /// let xa = [0.0, 1.0, 2.0, 3.0, 4.0];
    /// let ya = [0.0, 2.0, 4.0, 6.0, 8.0];
    ///
    /// let interp = CubicInterpolator::build(&xa, &ya)?;
    /// let spline = Spline::from_interpolator(interp, &xa, &ya);
    /// # Ok(())
    /// # }
    /// ```
    #[doc(alias = "gsl_spline_init")]
    #[must_use]
    pub fn from_interpolator(
        interpolator: impl Interpolation + Clone,
        xa: &[f64],
        ya: &[f64],
    ) -> Self {
        Self {
            xa: xa.to_owned().into_boxed_slice(),
            ya: ya.to_owned().into_boxed_slice(),
            interpolator: Box::new(interpolator),
        }
    }

    /// Returns a reference to the `Spline`'s `xa` data.
    #[must_use]
    pub fn xa(&self) -> &[f64] {
        &self.xa
    }

    /// Returns a reference to the `Spline`'s `ya` data.
    #[must_use]
    pub fn ya(&self) -> &[f64] {
        &self.ya
    }

    /// Returns the interpolated value `y` for a given point `x`, using the [`Accelerator`] `acc`.
    ///
    /// # Errors
    ///
    /// Returns a [`Domain1dError`] if `x` is outside the range of `xa`.
    ///
    /// # Example
    ///
    /// ```
    /// # use rsl_interpolation::*;
    /// # use approx::assert_relative_eq;
    /// # fn main() -> Result<(), InterpolationError>{
    /// let mut acc = Accelerator::new();
    ///
    /// let xa = [0.0, 1.0, 2.0, 3.0, 4.0];
    /// let ya = [0.0, 2.0, 4.0, 6.0, 8.0];
    /// let spline = Spline::build::<CubicInterpolator>(&xa, &ya)?;
    ///
    /// let y = spline.eval(1.5, &mut acc)?;
    /// assert_relative_eq!(y, 3.0);
    /// # Ok(())
    /// # }
    /// ```
    #[doc(alias = "gsl_spline_eval")]
    #[doc(alias = "gsl_spline_eval_e")]
    pub fn eval(&self, x: f64, acc: &mut Accelerator) -> Result<f64, Domain1dError> {
        self.interpolator.eval(&self.xa, &self.ya, x, acc)
    }

    /// Returns the interpolated value `y` for a given point `x`, using the [`Accelerator`] `acc`.
    ///
    /// # Note
    ///
    /// This function performs **no bound checking**, so when `x` is outside the range of `xa`,
    /// extrapolation is performed. See [`Spline::eval`].
    ///
    /// # Errors
    ///
    /// Returns a [`Domain1dError`] if `x` is outside the range of `xa`.
    ///
    /// # Example
    ///
    /// ```
    /// # use rsl_interpolation::*;
    /// # use approx::assert_relative_eq;
    /// # fn main() -> Result<(), InterpolationError>{
    /// let mut acc = Accelerator::new();
    ///
    /// let xa = [0.0, 1.0, 2.0, 3.0, 4.0];
    /// let ya = [0.0, 2.0, 4.0, 6.0, 8.0];
    /// let spline = Spline::build::<CubicInterpolator>(&xa, &ya)?;
    ///
    /// let y = spline.eval_extrap(15.0, &mut acc);
    /// assert_relative_eq!(y, 30.0);
    /// # Ok(())
    /// # }
    /// ```
    pub fn eval_extrap(&self, x: f64, acc: &mut Accelerator) -> f64 {
        self.interpolator.eval_extrap(&self.xa, &self.ya, x, acc)
    }

    /// Returns the derivative `dy/dx` of an interpolated function for a given point `x`, using the
    /// [`Accelerator`] `acc`.
    ///
    /// # Errors
    ///
    /// Returns a [`Domain1dError`] if `x` is outside the range of `xa`.
    ///
    /// # Example
    ///
    /// ```
    /// # use rsl_interpolation::*;
    /// # use approx::assert_relative_eq;
    /// # fn main() -> Result<(), InterpolationError>{
    /// let mut acc = Accelerator::new();
    ///
    /// let xa = [0.0, 1.0, 2.0, 3.0, 4.0];
    /// let ya = [0.0, 2.0, 4.0, 6.0, 8.0];
    ///
    /// let spline = Spline::build::<CubicInterpolator>(&xa, &ya)?;
    ///
    /// let dydx = spline.eval_deriv(1.5, &mut acc)?;
    /// assert_relative_eq!(dydx, 2.0);
    /// # Ok(())
    /// # }
    /// ```
    #[doc(alias = "gsl_spline_eval_deriv")]
    #[doc(alias = "gsl_spline_eval_deriv_e")]
    pub fn eval_deriv(&self, x: f64, acc: &mut Accelerator) -> Result<f64, Domain1dError> {
        self.interpolator.eval_deriv(&self.xa, &self.ya, x, acc)
    }

    /// Returns the second derivative `d²y/dx²` of an interpolated function for a given point `x`, using the
    /// [`Accelerator`] `acc`.
    ///
    /// # Errors
    ///
    /// Returns a [`Domain1dError`] if `x` is outside the range of `xa`.
    ///
    /// # Example
    /// ```
    /// # use rsl_interpolation::*;
    /// # use approx::assert_relative_eq;
    /// # fn main() -> Result<(), InterpolationError>{
    /// let mut acc = Accelerator::new();
    ///
    /// let xa = [0.0, 1.0, 2.0, 3.0, 4.0];
    /// let ya = [0.0, 2.0, 4.0, 6.0, 8.0];
    ///
    /// let spline = Spline::build::<CubicInterpolator>(&xa, &ya)?;
    ///
    /// let dydx = spline.eval_deriv2(1.5, &mut acc)?;
    /// assert_relative_eq!(dydx, 0.0);
    /// # Ok(())
    /// # }
    /// ```
    #[doc(alias = "gsl_spline_eval_deriv2")]
    #[doc(alias = "gsl_spline_eval_deriv2_e")]
    pub fn eval_deriv2(&self, x: f64, acc: &mut Accelerator) -> Result<f64, Domain1dError> {
        self.interpolator.eval_deriv2(&self.xa, &self.ya, x, acc)
    }

    /// Returns the interpolated value `y` and its derivative `dy/dx` on a given point `x`, using
    /// the [`Accelerator`] `acc`.
    ///
    /// This method is an optimization of [`eval`][Spline::eval] and [`eval_deriv`][Spline::eval_deriv],
    /// where both values are calculated with a single memory read.
    ///
    /// # Errors
    ///
    /// Returns a [`Domain1dError`] if `x` is outside the range of `xa`.
    ///
    /// # Example
    ///
    /// ```
    /// # use rsl_interpolation::*;
    /// # use approx::assert_relative_eq;
    /// # fn main() -> Result<(), InterpolationError>{
    /// let mut acc = Accelerator::new();
    ///
    /// let xa = [0.0, 1.0, 2.0, 3.0, 4.0];
    /// let ya = [0.0, 2.0, 4.0, 6.0, 8.0];
    ///
    /// let spline = Spline::build::<CubicInterpolator>(&xa, &ya)?;
    ///
    /// let x = 1.5;
    /// let eval = spline.eval(x, &mut acc)?;
    /// let eval_deriv = spline.eval_deriv(x, &mut acc)?;
    /// let (packed_eval, packed_eval_deriv)= spline.eval_packed(x, &mut acc)?;
    ///
    /// assert_relative_eq!(eval, packed_eval);
    /// assert_relative_eq!(eval_deriv, packed_eval_deriv);
    /// # Ok(())
    /// # }
    /// ```
    pub fn eval_packed(&self, x: f64, acc: &mut Accelerator) -> Result<(f64, f64), Domain1dError> {
        self.interpolator.eval_packed(&self.xa, &self.ya, x, acc)
    }

    /// Returns the interpolated value `y`, its derivative `dy/dx` and its second derivative `d²y/dx²`
    /// on a given point `x`, using the [`Accelerator`] `acc`.
    ///
    /// This method is an optimization of [`eval`][Spline::eval], [`eval_deriv`][Spline::eval_deriv]
    /// and [`eval_deriv2`][Spline::eval_deriv2], where all three values are calculated with a single
    /// memory read.
    ///
    /// # Errors
    ///
    /// Returns a [`Domain1dError`] if `x` is outside the range of `xa`.
    ///
    /// # Example
    ///
    /// ```
    /// # use rsl_interpolation::*;
    /// # use approx::assert_relative_eq;
    /// # fn main() -> Result<(), InterpolationError>{
    /// let mut acc = Accelerator::new();
    ///
    /// let xa = [0.0, 1.0, 2.0, 3.0, 4.0];
    /// let ya = [0.0, 2.0, 4.0, 6.0, 8.0];
    ///
    /// let spline = Spline::build::<CubicInterpolator>(&xa, &ya)?;
    ///
    /// let x = 1.5;
    /// let eval = spline.eval(x, &mut acc)?;
    /// let eval_deriv = spline.eval_deriv(x, &mut acc)?;
    /// let eval_deriv2 = spline.eval_deriv2(x, &mut acc)?;
    /// let (packed_eval, packed_eval_deriv, packed_eval_deriv2) =
    ///     spline.eval_packed2(x, &mut acc)?;
    ///
    /// assert_relative_eq!(eval, packed_eval);
    /// assert_relative_eq!(eval_deriv, packed_eval_deriv);
    /// assert_relative_eq!(eval_deriv2, packed_eval_deriv2);
    /// # Ok(())
    /// # }
    /// ```
    pub fn eval_packed2(
        &self,
        x: f64,
        acc: &mut Accelerator,
    ) -> Result<(f64, f64, f64), Domain1dError> {
        self.interpolator.eval_packed2(&self.xa, &self.ya, x, acc)
    }

    /// Returns the numerical integral of an interpolated function over the range [`a` ,`b`], using the
    /// [`Accelerator`] `acc`.
    ///
    /// # Errors
    ///
    /// Returns a [`Domain1dError`] if `a` or `b` is outside the range of xa.
    ///
    /// # Example
    /// ```
    /// # use rsl_interpolation::*;
    /// # use approx::assert_relative_eq;
    /// # fn main() -> Result<(), InterpolationError>{
    /// let mut acc = Accelerator::new();
    ///
    /// let xa = [0.0, 1.0, 2.0, 3.0, 4.0];
    /// let ya = [0.0, 2.0, 4.0, 6.0, 8.0];
    ///
    /// let spline = Spline::build::<CubicInterpolator>(&xa, &ya)?;
    ///
    /// let int = spline.eval_integ(0.0, 2.0, &mut acc)?;
    /// assert_relative_eq!(int, 4.0);
    /// # Ok(())
    /// # }
    /// ```
    #[doc(alias = "gsl_spline_eval_integ")]
    #[doc(alias = "gsl_spline_eval_integ_e")]
    pub fn eval_integ(&self, a: f64, b: f64, acc: &mut Accelerator) -> Result<f64, Domain1dError> {
        self.interpolator.eval_integ(&self.xa, &self.ya, a, b, acc)
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::*;

    #[test]
    fn build() {
        let xa = [0.0, 1.0, 2.0, 3.0, 4.0];
        let ya = [0.0, 2.0, 4.0, 6.0, 8.0];

        let spline = Spline::build::<CubicInterpolator>(&xa, &ya).unwrap();
        let spline = spline.clone();

        assert_eq!(spline.xa(), xa);
        assert_eq!(spline.ya(), ya);
    }

    #[test]
    fn from_interpolator() {
        let xa = [0.0, 1.0, 2.0, 3.0, 4.0];
        let ya = [0.0, 2.0, 4.0, 6.0, 8.0];

        let interp = CubicInterpolator::build(&xa, &ya).unwrap();
        let spline = Spline::from_interpolator(interp, &xa, &ya);
        let spline = spline.clone();

        assert_eq!(spline.xa(), xa);
        assert_eq!(spline.ya(), ya);
    }
}
