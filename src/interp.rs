//! `Interpolation` and `BuildInterpolator` traits definition.

use crate::{Accelerator, Domain1dError, InterpolationError, check_if_inbounds};

/// 1D Interpolator build method.
pub trait BuildInterpolator: Interpolation + Sized {
    /// The minimum required number of data points.
    #[doc(alias = "gsl_interp_min_size")]
    const MIN_SIZE: usize;

    /// Builds the Interpolator.
    #[doc(alias = "gsl_interp_init")]
    #[expect(clippy::missing_errors_doc, reason = "documented on the implementors")]
    fn build(xa: &[f64], ya: &[f64]) -> Result<Self, InterpolationError>;
}

/// Defines the available interpolation methods.
#[expect(private_bounds, reason = "needed to make Box<dyn Interpolation> Clone")]
pub trait Interpolation: DynInterpolationClone + Send + Sync + 'static {
    /// Returns the interpolated value `y` for a given point `x`, using the data arrays `xa` and `ya` and
    /// the [`Accelerator`] `acc`.
    ///
    /// # Note
    ///
    /// This function only performs the bounds check, and then calls [`Interpolation::eval_extrap`], where
    /// the actual evaluation is implemented.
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
    /// let xa = [0.0, 1.0, 2.0];
    /// let ya = [0.0, 2.0, 4.0];
    /// let interp = CubicInterpolator::build(&xa, &ya)?;
    /// let mut acc = Accelerator::new();
    ///
    /// let y = interp.eval(&xa, &ya, 1.5, &mut acc)?;
    /// assert_relative_eq!(y, 3.0);
    /// # Ok(())
    /// # }
    /// ```
    #[doc(alias = "gsl_interp_eval")]
    #[doc(alias = "gsl_interp_eval_e")]
    fn eval(
        &self,
        xa: &[f64],
        ya: &[f64],
        x: f64,
        acc: &mut Accelerator,
    ) -> Result<f64, Domain1dError> {
        check_if_inbounds(xa, x)?;
        Ok(self.eval_extrap(xa, ya, x, acc))
    }

    /// Returns the interpolated value `y` for a given point `x`, using the data arrays `xa` and `ya` and
    /// the [`Accelerator`] `acc`.
    ///
    /// # Note
    ///
    /// This function performs **no bound checking**, so when `x` is outside the range of `xa`,
    /// extrapolation is performed. See [`Interpolation::eval`].
    ///
    /// # Example
    ///
    /// ```
    /// # use rsl_interpolation::*;
    /// # use approx::assert_relative_eq;
    /// # fn main() -> Result<(), InterpolationError>{
    /// let xa = [0.0, 1.0, 2.0];
    /// let ya = [0.0, 2.0, 4.0];
    /// let interp = CubicInterpolator::build(&xa, &ya)?;
    /// let mut acc = Accelerator::new();
    ///
    /// let y = interp.eval_extrap(&xa, &ya, 60.0, &mut acc);
    /// assert_relative_eq!(y, 120.0);
    /// # Ok(())
    /// # }
    /// ```
    fn eval_extrap(&self, xa: &[f64], ya: &[f64], x: f64, acc: &mut Accelerator) -> f64;

    /// Returns the derivative `dy/dx` of an interpolated function for a given point `x`, using the
    /// data arrays `xa` and `ya` and the [`Accelerator`] `acc`.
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
    /// let xa = [0.0, 1.0, 2.0];
    /// let ya = [0.0, 2.0, 4.0];
    /// let interp = CubicInterpolator::build(&xa, &ya)?;
    /// let mut acc = Accelerator::new();
    ///
    /// let dydx = interp.eval_deriv(&xa, &ya, 1.5, &mut acc)?;
    /// assert_relative_eq!(dydx, 2.0);
    /// # Ok(())
    /// # }
    /// ```
    #[doc(alias = "gsl_interp_eval_deriv")]
    #[doc(alias = "gsl_interp_eval_deriv_e")]
    fn eval_deriv(
        &self,
        xa: &[f64],
        ya: &[f64],
        x: f64,
        acc: &mut Accelerator,
    ) -> Result<f64, Domain1dError>;

    /// Returns the second derivative `d²y/dx²` of an interpolated function for a given point `x`, using the
    /// data arrays `xa` and `ya` and the [`Accelerator`] `acc`.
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
    /// let xa = [0.0, 1.0, 2.0];
    /// let ya = [0.0, 2.0, 4.0];
    /// let interp = CubicInterpolator::build(&xa, &ya)?;
    /// let mut acc = Accelerator::new();
    ///
    /// let dydx2 = interp.eval_deriv2(&xa, &ya, 1.5, &mut acc)?;
    /// assert_relative_eq!(dydx2, 0.0);
    /// # Ok(())
    /// # }
    /// ```
    #[doc(alias = "gsl_interp_eval_deriv2")]
    #[doc(alias = "gsl_interp_eval_deriv2_e")]
    fn eval_deriv2(
        &self,
        xa: &[f64],
        ya: &[f64],
        x: f64,
        acc: &mut Accelerator,
    ) -> Result<f64, Domain1dError>;

    /// Returns the interpolated value `y` and its derivative `dy/dx` on a given point `x`, using
    /// the data arrays `xa` and `ya` and the [`Accelerator`] `acc`.
    ///
    /// This method is an optimization of [`eval`][Interpolation::eval] and
    /// [`eval_deriv`][Interpolation::eval_deriv], where both values are calculated with a single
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
    /// let xa = [0.0, 1.0, 2.0];
    /// let ya = [0.0, 2.0, 4.0];
    /// let interp = CubicInterpolator::build(&xa, &ya)?;
    /// let mut acc = Accelerator::new();
    ///
    /// let x = 1.5;
    /// let eval = interp.eval(&xa, &ya, x, &mut acc)?;
    /// let eval_deriv = interp.eval_deriv(&xa, &ya, x, &mut acc)?;
    /// let (packed_eval, packed_eval_deriv)= interp.eval_packed(&xa, &ya, x, &mut acc)?;
    ///
    /// assert_relative_eq!(eval, packed_eval);
    /// assert_relative_eq!(eval_deriv, packed_eval_deriv);
    /// # Ok(())
    /// # }
    /// ```
    fn eval_packed(
        &self,
        xa: &[f64],
        ya: &[f64],
        x: f64,
        acc: &mut Accelerator,
    ) -> Result<(f64, f64), Domain1dError>;

    /// Returns the interpolated value `y`, its derivative `dy/dx` and its second derivative `d²y/dx²`
    /// on a given point `x`, using the data arrays `xa` and `ya` and the [`Accelerator`] `acc`.
    ///
    /// This method is an optimization of [`eval`][Interpolation::eval],
    /// [`eval_deriv`][Interpolation::eval_deriv] and [`eval_deriv2`][Interpolation::eval_deriv2], where
    /// all three values are calculated with a single memory read.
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
    /// let xa = [0.0, 1.0, 2.0];
    /// let ya = [0.0, 2.0, 4.0];
    /// let interp = CubicInterpolator::build(&xa, &ya)?;
    /// let mut acc = Accelerator::new();
    ///
    /// let x = 1.5;
    /// let eval = interp.eval(&xa, &ya, x, &mut acc)?;
    /// let eval_deriv = interp.eval_deriv(&xa, &ya, x, &mut acc)?;
    /// let eval_deriv2 = interp.eval_deriv2(&xa, &ya, x, &mut acc)?;
    /// let (packed_eval, packed_eval_deriv, packed_eval_deriv2) =
    ///     interp.eval_packed2(&xa, &ya, x, &mut acc)?;
    ///
    /// assert_relative_eq!(eval, packed_eval);
    /// assert_relative_eq!(eval_deriv, packed_eval_deriv);
    /// assert_relative_eq!(eval_deriv2, packed_eval_deriv2);
    /// # Ok(())
    /// # }
    /// ```
    fn eval_packed2(
        &self,
        xa: &[f64],
        ya: &[f64],
        x: f64,
        acc: &mut Accelerator,
    ) -> Result<(f64, f64, f64), Domain1dError>;

    /// Returns the numerical integral of an interpolated function over the range [`a` ,`b`], using the
    /// data arrays `xa` and `ya` and the [`Accelerator`] `acc`.
    ///
    /// # Errors
    ///
    /// Returns a [`Domain1dError`] if `a` or `b` is outside the range of xa.
    ///
    /// # Example
    ///
    /// ```
    /// # use rsl_interpolation::*;
    /// # use approx::assert_relative_eq;
    /// # fn main() -> Result<(), InterpolationError>{
    /// let xa = [0.0, 1.0, 2.0];
    /// let ya = [0.0, 2.0, 4.0];
    /// let interp = CubicInterpolator::build(&xa, &ya)?;
    /// let mut acc = Accelerator::new();
    ///
    /// let int = interp.eval_integ(&xa, &ya, 0.0, 2.0, &mut acc)?;
    /// assert_relative_eq!(int, 4.0);
    /// # Ok(())
    /// # }
    /// ```
    #[doc(alias = "gsl_interp_eval_integ")]
    #[doc(alias = "gsl_interp_eval_integ_e")]
    fn eval_integ(
        &self,
        xa: &[f64],
        ya: &[f64],
        a: f64,
        b: f64,
        acc: &mut Accelerator,
    ) -> Result<f64, Domain1dError>;
}

/// HACK: to make [`Box<dyn Interpolation>`] Clone.
/// <https://stackoverflow.com/questions/30353462/how-to-clone-a-struct-storing-a-boxed-trait-object>.
trait DynInterpolationClone {
    fn clone_box(&self) -> Box<dyn Interpolation>;
}

impl<T> DynInterpolationClone for T
where
    T: 'static + Interpolation + Clone,
{
    fn clone_box(&self) -> Box<dyn Interpolation> {
        Box::new(self.clone())
    }
}

impl Clone for Box<dyn Interpolation> {
    fn clone(&self) -> Self {
        self.clone_box()
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::*;

    #[test]
    fn dyn_clone() {
        let xa = [0.0, 1.0, 2.0, 3.0, 4.0];
        let ya = [0.0, 2.0, 4.0, 6.0, 8.0];

        let interp: Box<dyn Interpolation> = Box::new(CubicInterpolator::build(&xa, &ya).unwrap());

        let _ = interp.clone();
    }
}
