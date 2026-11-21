//! # Interfaces and types for calculating summaries of variation data.
//!
//! ## Normalisation of statistic values
//!
//! The API in this module does not enable the calculation of statistics
//! normalised by the number of sites assayed for variation.
//! It is common (and preferable) to report many statistics as a value
//! "per site".
//! (For example, the value of [`Diversity`] divided by the length of a genomic interval.)
//! However, we are not able to know those denoninator values here!
//! For example, it is impossible for us to know the nature of the input leading to
//! an instance of [`SampleAlleleCounts`].
//! Upstream of the input types, we cannot make any general statements about the origins
//! of the contents of VCF/BCF or VCF Zarr files.
//! For example, we must remain agnostic as to whether the variation data was the result
//! of something like a "SNP chip" or was the output of some kind of sequencing/resequencing
//! effort.
//! Related concerns apply to tree sequence input.
//!
//! These concerns boil down to what we know about missing data at sites that are
//! considered invariant in the sample.
//! For a SNP chip, such sites were not assayed to begin with.
//! For sequencing studies, we would need to know how much missing data, etc.,
//! was present in sites **not** included when building a [`SampleAlleleCounts`].
//!
//! Much has been written on this topic and reviewing it is beyond the scope of API
//! documentation.
//! Other tools exist to assist with calculating the denominators.
//! To the extent that we directly support such tools in future releases, such support
//! will be located in another module of this crate (or perhaps in a different crate).
//!
//! What we will leave you with is that, given some other tool, the following pseudocode
//! makes sense:
//!
//! ```ignore
//! # let counts = popgen::SampleAlleleCounts::default();
//! # let coverage_info = vec![];
//! # use popgen::stats::Diversity;
//! # fn calculate_diversity_and_denominator(_:&popgen::SampleAlleleCounts, _: &[i32]) -> (Diversity, f64) { (popgen::stats::Diversity::default(), 1.)}
//! // "coverage_info" is some hypothetical type that allows the denominator to be obtained
//! let values: (Diversity, f64) = calculate_diversity_and_denominator(&counts, &coverage_info);
//! // Get the per site value of the statistic
//! let div_per_site = f64::from(values.0) / values.1;
//! ```
//!
//! ## Examples
//!
//! ### Calculating site statistics for all samples sets
//!
//! ```rust
//! # use std::num::NonZeroUsize;
//! # use popgen::PopgenError;
//! # use popgen::stats::{Diversity, UnpolarisedSiteStat};
//! # let data = [[[10, 5], [8, 7]], [[11, 3], [1, 14]]];
//! # let mut counts = popgen::SampleAlleleCounts::of_empty_sample_sets(NonZeroUsize::new(2).unwrap());
//! # counts
//! #     .extend_sample_sets_from_site_iter(data[0].iter().map(|v| (v, 15)))
//! #     .unwrap();
//! # counts
//! #     .extend_sample_sets_from_site_iter(data[1].iter().map(|v| (v, 15)))
//! #     .unwrap();
//! let div: Vec<Result<Diversity, PopgenError>> = counts
//!     .iter_sample_sets()
//!     .map(|s| Diversity::try_from_iter_sites(s.into_iter()))
//!     .collect::<Vec<_>>();
//! # assert!(div.iter().all(|i| i.is_ok()));
//! # assert_eq!(div.len(), counts.num_sample_sets());
//! ```
//!
//! Combining with [`Iterator::enumerate`] allows filtering of sample sets:
//!
//! ```rust
//! # use std::num::NonZeroUsize;
//! # use popgen::PopgenError;
//! # use popgen::stats::{Diversity, UnpolarisedSiteStat};
//! # let data = [[[10, 5], [8, 7]], [[11, 3], [1, 14]]];
//! # let mut counts = popgen::SampleAlleleCounts::of_empty_sample_sets(NonZeroUsize::new(2).unwrap());
//! # counts
//! #     .extend_sample_sets_from_site_iter(data[0].iter().map(|v| (v, 15)))
//! #     .unwrap();
//! # counts
//! #     .extend_sample_sets_from_site_iter(data[1].iter().map(|v| (v, 15)))
//! #     .unwrap();
//! let div: Vec<Result<Diversity, PopgenError>> = counts
//!     .iter_sample_sets()
//!     .enumerate()
//!     .filter_map(|(index, s)| {
//!         if index > 0 {
//!             Some(Diversity::try_from_iter_sites(s.into_iter()))
//!         } else {
//!             None
//!         }
//!     })
//!     .collect::<Vec<_>>();
//! # assert!(div.iter().all(|i| i.is_ok()));
//! # assert_eq!(div.len(), counts.num_sample_sets() - 1);
//! ```
//!
//! For statistics like [`TajimasD`] that are compositions of others and are calculated
//! via "builder" types like [`TajimasDBuilder`], one can simply map to the final type
//! during iteration using standard approaches like [`Result::and_then`]:
//!
//! ```rust
//! # use std::num::NonZeroUsize;
//! # use popgen::PopgenError;
//! # use popgen::stats::{TajimasD, TajimasDBuilder, UnpolarisedSiteStat};
//! # let data = [[[10, 5], [8, 7]], [[11, 3], [1, 14]]];
//! # let mut counts = popgen::SampleAlleleCounts::of_empty_sample_sets(NonZeroUsize::new(2).unwrap());
//! # counts
//! #     .extend_sample_sets_from_site_iter(data[0].iter().map(|v| (v, 15)))
//! #     .unwrap();
//! # counts
//! #     .extend_sample_sets_from_site_iter(data[1].iter().map(|v| (v, 15)))
//! #     .unwrap();
//! let tajd: Vec<Result<TajimasD, PopgenError>> = counts
//!     .iter_sample_sets()
//!     .map(|s| {
//!         let res = TajimasDBuilder::try_from_iter_sites(s.into_iter());
//!         res.and_then(|builder| Ok(builder.build()))
//!     })
//!     .collect::<Vec<_>>();
//! # assert!(tajd.iter().all(|i| i.is_ok()));
//! # assert_eq!(tajd.len(), counts.num_sample_sets());
//! ```
//!
//! The previous examples delay error handling until the collected vector is processed.
//! In cases where it is desirable to short-circuit when an error happens, use a
//! standard `for` loop and/or unwrap results during iteration.

use crate::traits::TryReduce;
use crate::util::StrictlyLowerTriangular;
use crate::{AlleleCounts, Count, PopgenError, PopgenResult, SampleAlleleCounts};
use std::cmp::max;

macro_rules! newtype_display {
    ($stat: ty) => {
        impl std::fmt::Display for $stat {
            fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                write!(f, "{}", self.0)
            }
        }
    };
}

macro_rules! from_newtype {
    ($stat: ty, $repr: ty) => {
        impl From<$stat> for $repr {
            fn from(value: $stat) -> Self {
                value.0
            }
        }
    };
}

macro_rules! newtype_partial_eq_partial_ord {
    ($stat: ty, $repr: ty) => {
        impl PartialEq<$repr> for $stat {
            fn eq(&self, other: &$repr) -> bool {
                self.0.eq(other)
            }
        }

        impl PartialEq<$stat> for $repr {
            fn eq(&self, other: &$stat) -> bool {
                self.eq(&other.0)
            }
        }

        impl PartialOrd<$repr> for $stat {
            fn partial_cmp(&self, other: &$repr) -> Option<std::cmp::Ordering> {
                self.0.partial_cmp(other)
            }
        }

        impl PartialOrd<$stat> for $repr {
            fn partial_cmp(&self, other: &$stat) -> Option<std::cmp::Ordering> {
                self.partial_cmp(&other.0)
            }
        }
    };
}

macro_rules! f64_stat_newtype_trait_impls {
    ($stat: ty) => {
        newtype_display!($stat);
        from_newtype!($stat, f64);
        newtype_partial_eq_partial_ord!($stat, f64);
    };
}

/// A statistic calculable by iterating over variation at individual sites
/// without needing to distinguish ancestral from derived allele states.
pub trait UnpolarisedSiteStat {
    /// Instantiate a `Self` from an iterator over [`AlleleCounts`].
    ///
    /// The default implementation depends on [`UnpolarisedSiteStat::add_site`].
    /// It also errors on an empty iterator, because the semantics of an empty iterator are unclear:
    /// * Were all sites monomorphic?
    /// * Were there no samples in this region?
    /// * Was data filtered out for another reason?
    /// * Is the statistic implementing this trait well-defined for such an empty input?
    ///   The default implementation assumes it is not.
    ///
    /// Implementors are free to re-implement this function to change those semantics, including handling [`PopgenError`] variants as they deem appropriate.
    ///
    /// # Errors
    ///
    /// * If the iterator is empty, implementors may return [`PopgenError::EmptySiteCounts`] (see above for potential reasons).
    /// * Any error resulting from adding a single site ([`Self::add_site`]) may also be raised.
    fn try_from_iter_sites<'counts, I>(mut iter: I) -> Result<Self, PopgenError>
    where
        I: Iterator<Item = AlleleCounts<'counts>>,
        Self: Default,
    {
        let first = iter.next();
        if let Some(f) = first {
            let mut ret = Self::default();
            ret.add_site(f)?;
            for site in iter {
                ret.add_site(site)?
            }

            Ok(ret)
        } else {
            Err(PopgenError::EmptySiteCounts)
        }
    }

    /// Update the value of a statistic from a [`AlleleCounts`]
    ///
    /// # Errors
    ///
    /// * Implementations should return [`PopgenError::CalculationError`]
    ///   if updating results in an invalid value.
    ///
    /// # Notes
    ///
    /// In general, one cannot assume that an update can be rolled
    /// back in the event of an error.
    ///
    /// [`crate::SampleAlleleCounts`] and [`crate::SampleAlleleCounts`] are designed
    /// such that `site` cannot contain empty data. However, it is valuable
    /// for implementations of this function to at least do the following:
    /// ```no_compile
    /// debug_assert!(!site.counts().is_empty());
    /// ```
    fn add_site(&mut self, site: AlleleCounts) -> Result<(), PopgenError>;
}

/// Obtain a low-level ("raw") representation of a statistic.
/// The lifetime accomodates the concept that a statistic may not be one-dimensional,
/// for example needing to yield a slice.
///
/// # Notes
///
/// * This trait is not required to be implemented by a statistic.
/// * A developer could also choose to implemement [`From`] to consume
///   a statistic type into a low-level type.
pub trait StatRepresentation<'stat> {
    /// The output type
    type Output;
    /// Return [`Self::Output`]
    fn as_raw(&'stat self) -> Self::Output;
}

// TODO: name may not be great
#[allow(missing_docs)]
#[doc(hidden)]
pub fn combined_unpolarised_stat<
    T: UnpolarisedSiteStat + Default,
    I: IntoIterator<Item = usize>,
>(
    counts: &SampleAlleleCounts,
    sample_set_indexes: I,
) -> Result<T, PopgenError> {
    if counts.is_empty() {
        // Is this REALLY an Error or a "None" situation?
        return Err(PopgenError::EmptySiteCounts);
    }
    let mut stat = T::default();
    let mut combined_counts = vec![];
    let sample_set_indexes = sample_set_indexes.into_iter().collect::<Vec<_>>();
    for site_index in 0..counts.num_sites() {
        combined_counts.clear();
        // site_index is valid unless we have data structure
        // integrity issues. Therefore the only way to receive
        // None here is via an invalid sample set index
        let ac = counts
            .get_site(
                site_index,
                *sample_set_indexes
                    .first()
                    // NOTE: not really the right variant?
                    .ok_or(PopgenError::InvalidSampleSet)?,
            )
            .ok_or(PopgenError::InvalidSampleSet)?;
        combined_counts.extend_from_slice(ac.counts());
        let mut total_sample_size = ac.total_alleles();
        for &sample_set_num in sample_set_indexes.iter().skip(1) {
            let ac = counts
                .get_site(site_index, sample_set_num)
                .ok_or(PopgenError::InvalidSampleSet)?;
            // This assert must pass, else we have serious data
            // structure integrity issues.
            // The hope is that the assertion makes the summation loop
            // below easier to optimize
            assert_eq!(combined_counts.len(), ac.counts().len());
            for (a, b) in combined_counts.iter_mut().zip(ac.counts()) {
                *a += *b;
            }
            total_sample_size += ac.total_alleles();
        }
        let ac = AlleleCounts::new(&combined_counts, total_sample_size)?;
        stat.add_site(ac)?;
    }
    Ok(stat)
}

/// The expected number of differences between two samples over all sites, the "expected pairwise diversity".
///
/// Note that this statistic is **not defined** over an empty dataset; the denominator is the number of valid pairwise comparisons, which is 0 in this case.
/// Users should only use the [`Default`] implementation if they plan to do updates after construction, or to impute a value in response to [`PopgenError::EmptySiteCounts`].
///
/// The default value is `0.0`:
/// ```
/// # use popgen::stats::Diversity;
/// use popgen::stats::UnpolarisedSiteStat;
/// use popgen::stats::StatRepresentation;
///
/// assert_eq!(Diversity::default().as_raw(), 0.0);
/// ```
#[derive(Debug, Copy, Clone, Default, PartialEq, PartialOrd)]
#[repr(transparent)]
pub struct Diversity(f64);

f64_stat_newtype_trait_impls!(Diversity);

impl UnpolarisedSiteStat for Diversity {
    fn add_site(&mut self, site: AlleleCounts) -> Result<(), PopgenError> {
        debug_assert!(!site.counts().is_empty());

        let mut sum = 0_i64;
        let mut n_homozygous = 0_i64;

        for c in site.counts() {
            sum += c;
            n_homozygous += c * (c - 1);
        }

        let n_comparisons = sum * (sum - 1);

        // technically, there is a factor of two in both dividend and divisor, but we may ignore them together
        self.0 += 1f64 - (n_homozygous as f64) / (n_comparisons as f64);

        if self.0.is_nan() {
            Err(PopgenError::CalculationError)
        } else {
            Ok(())
        }
    }
}

impl TryReduce for Diversity {
    type Error = crate::PopgenError;
    fn try_reduce(self, other: Self) -> Result<Self, Self::Error>
    where
        Self: Sized,
    {
        let rv = self.as_raw() + other.as_raw();
        if !rv.is_finite() || rv < 0.0 {
            Err(PopgenError::CalculationError)
        } else {
            Ok(Diversity(rv))
        }
    }
}

impl<'statistic> StatRepresentation<'statistic> for Diversity {
    type Output = f64;
    fn as_raw(&'statistic self) -> Self::Output {
        self.0
    }
}

/// Watterson's theta: see [Watterson's article](https://doi.org/10.1016%2F0040-5809%2875%2990020-9) and [Wikipedia](https://en.wikipedia.org/wiki/Watterson_estimator)
///
/// Note that this statistic is **not defined** over an empty dataset, because there would be zero samples.
/// Users should only use the [`Default`] implementation if they plan to do updates after construction, or to impute a value in response to [`PopgenError::EmptySiteCounts`].
///
/// The default value is `0.0`:
/// ```
/// # use popgen::stats::WattersonsTheta;
/// use popgen::stats::UnpolarisedSiteStat;
/// use popgen::stats::StatRepresentation;
///
/// assert_eq!(WattersonsTheta::default().as_raw(), 0.0);
/// ```
#[derive(Debug, Copy, Clone, Default, PartialEq, PartialOrd)]
#[repr(transparent)]
pub struct WattersonsTheta(f64);

f64_stat_newtype_trait_impls!(WattersonsTheta);

impl UnpolarisedSiteStat for WattersonsTheta {
    fn add_site(&mut self, site: AlleleCounts) -> Result<(), PopgenError> {
        debug_assert!(!site.counts().is_empty());

        // requires rust 1.88
        let (chunks, remainder) = site.counts().as_chunks::<2>();

        let mut num_variants = 0;
        let mut total_samples = 0;
        for w in chunks {
            w.iter().filter(|&&c| c > 0).for_each(|&c| {
                num_variants += 1;
                total_samples += c;
            })
        }

        remainder.iter().filter(|&&c| c > 0).for_each(|&c| {
            num_variants += 1;
            total_samples += c;
        });

        if num_variants != 1 {
            let harmonic = (1..total_samples).map(|i| 1f64 / i as f64).sum::<f64>();
            self.0 += (num_variants - 1) as f64 / harmonic;
        }

        Ok(())
    }
}

impl<'statistic> StatRepresentation<'statistic> for WattersonsTheta {
    type Output = f64;
    fn as_raw(&'statistic self) -> Self::Output {
        self.0
    }
}

impl TryReduce for WattersonsTheta {
    type Error = crate::PopgenError;
    fn try_reduce(self, other: Self) -> Result<Self, Self::Error>
    where
        Self: Sized,
    {
        let rv = self.as_raw() + other.as_raw();
        if !rv.is_finite() || rv < 0.0 {
            Err(PopgenError::CalculationError)
        } else {
            Ok(Self(rv))
        }
    }
}

/// Tajima's D, as proposed in [Tajima 1989](https://academic.oup.com/genetics/article/123/3/585/5998755?login=false).
/// See also [Wikipedia](https://en.wikipedia.org/wiki/Tajima%27s_D#Mathematical_details) for the equations restated.
///
/// Note that this statistic is **not defined** over an empty dataset, because it depends on [`Diversity`] (see that documentation).
/// Users should only use the [`Default`] implementation if they plan to do updates after construction, or to impute a value in response to [`PopgenError::EmptySiteCounts`].
///
/// Tajima's D is derived from [`Diversity`] and [`WattersonsTheta`], and [`Diversity`] is not defined over an empty dataset, so the default value is not meaningful.
///
/// This type deliberately does not implement [`StatRepresentation`], because it does not store a final scalar value.
/// This is why it is referred to as a builder.
/// The scalar value can be computed on demand using [`Self::build`].
#[derive(Debug, Copy, Clone, Default)]
pub struct TajimasDBuilder {
    k_hat: Diversity,
    theta: WattersonsTheta,
    num_samples: usize,
    num_sites: usize,
}

impl UnpolarisedSiteStat for TajimasDBuilder {
    fn add_site(&mut self, site: AlleleCounts) -> Result<(), PopgenError> {
        debug_assert!(!site.counts().is_empty());
        self.k_hat.add_site(site.clone())?;
        self.theta.add_site(site.clone())?;

        self.num_sites += 1;
        // this is not perfect but that's fine
        self.num_samples = max(self.num_samples, site.total_alleles() as usize);
        Ok(())
    }
}

impl TajimasDBuilder {
    /// Compute a scalar value from this type, returning a frozen, non-updatable [`TajimasD`].
    pub fn build(&self) -> TajimasD {
        // we are going to stick as closely as feasible to the exact nomenclature of the paper

        let n = self.num_samples;

        // eqn 3
        let a_1 = (1..n).map(|i| 1f64 / (i as f64)).sum::<f64>();
        // eqn 4
        let a_2 = (1..n).map(|i| 1f64 / ((i * i) as f64)).sum::<f64>();

        let n = n as f64;

        // eqn 8
        let b_1 = (n + 1.) / (3. * (n - 1.));
        // eqn 9
        let b_2 = (2. * (n * n + n + 3.)) / (9. * n * (n - 1.));

        // eqn 28
        let d = self.k_hat.as_raw() - self.theta.as_raw();

        // eqn 31
        let c_1 = b_1 - 1. / a_1;
        // eqn 32
        let c_2 = b_2 - (n + 2.) / (a_1 * n) + (a_2 / (a_1 * a_1));

        // eqn 36
        let e_1 = c_1 / a_1;
        // eqn 37
        let e_2 = c_2 / (a_1 * a_1 + a_2);

        #[allow(non_snake_case)]
        let S = self.num_sites as f64;

        let denom = e_1 * S + e_2 * S * (S - 1.);
        TajimasD(if denom > 0. {
            // eqn 38
            d / denom.sqrt()
        } else {
            // We return not-a-number instead of inf
            // when the denominator is invalid.
            f64::NAN
        })
    }
}

/// A computed, finalized value of Tajima's D.
/// See [`TajimasDBuilder`] for information about this statistic.
///
/// This type only stores a scalar value.
/// That means that this type cannot be updated (that is, it is not [`UnpolarisedSiteStat`]).
/// However, unlike the parent type [`TajimasDBuilder`], this type _does_ implement [`StatRepresentation`].
#[derive(Debug)]
#[repr(transparent)]
pub struct TajimasD(f64);
f64_stat_newtype_trait_impls!(TajimasD);

impl<'statistic> StatRepresentation<'statistic> for TajimasD {
    type Output = f64;

    fn as_raw(&'statistic self) -> Self::Output {
        self.0
    }
}

impl TryReduce for TajimasDBuilder
where
    Diversity: TryReduce,
    WattersonsTheta: TryReduce,
{
    type Error = PopgenError;
    fn try_reduce(self, other: Self) -> Result<Self, Self::Error>
    where
        Self: Sized,
    {
        let k_hat = self.k_hat.try_reduce(other.k_hat)?;
        let theta = self.theta.try_reduce(other.theta)?;
        let num_sites = self.num_sites + other.num_sites;
        let num_samples = max(self.num_samples, other.num_samples);
        Ok(Self {
            k_hat,
            theta,
            num_sites,
            num_samples,
        })
    }
}

/// Fixation statistics as in [Charlesworth (1998)](https://doi.org/10.1093/oxfordjournals.molbev.a025953) and [Peter, 2016](https://pubmed.ncbi.nlm.nih.gov/26857625/).
///
/// Construction of this type from an arbitrary collection of [`crate::SampleAlleleCounts`] is not sound,
/// because the invariant of [`crate::counts::SampleAlleleCounts`] is required.
#[allow(non_camel_case_types)]
#[allow(non_snake_case)]
#[derive(Clone, Debug)]
pub struct FStatistics {
    /// (sample set number, weight) pairs
    sample_sets: Vec<(usize, f64)>,
    // total pi_t derivable from other terms, no need to store anything new
    /// for pi_s
    diversity_within: Vec<f64>,
    // keep numerator and denominator apart for incremental update
    pi_s: (f64, f64),
    /// for pi_b
    divergence_between: StrictlyLowerTriangular<f64>,
    pi_b: (f64, f64),
}

impl FStatistics {
    fn new() -> Self {
        Self {
            sample_sets: vec![],
            diversity_within: vec![],
            pi_s: (0.0, 0.0),
            divergence_between: StrictlyLowerTriangular::new(),
            pi_b: (0.0, 0.0),
        }
    }

    /// Add a sample set and its weight for this statistic.
    /// It is assumed that the inputted weight(s) sum to 1.
    ///
    /// # Errors
    /// See [`crate::stats::GlobalPi`].
    ///
    /// # Panics
    /// If `sample_set_num` is out of bounds.
    fn add_sample_set(
        &mut self,
        sample_sets: &SampleAlleleCounts,
        sample_set_num: usize,
        weight: f64,
    ) -> Result<(), PopgenError> {
        let diversity_new_site = Diversity::try_from_iter_sites(
            sample_sets
                .iter_sample_set(sample_set_num)
                .ok_or(PopgenError::InvalidSampleSet)?,
        )?
        .as_raw();
        self.diversity_within.push(diversity_new_site);

        self.pi_s.0 += weight * weight * diversity_new_site;
        self.pi_s.1 += weight * weight;

        // there are more possible pairs of sample sets now
        self.divergence_between.extend(self.sample_sets.iter().map(
            |(existing_pop, existing_pop_weight)| {
                let divergence_ij = sample_sets
                    .iter_sample_set(*existing_pop)
                    .unwrap()
                    .zip(sample_sets.iter_sample_set(sample_set_num).unwrap())
                    .map(|(s1, s2)| {
                        if s1.total_alleles() == 0 || s2.total_alleles() == 0 {
                            return Err(PopgenError::EmptySiteCounts);
                        }

                        // do complement of diversity, i.e. expected homozygosity

                        let total_comparisons = (s1.counts().iter().sum::<Count>()
                            * s2.counts().iter().sum::<Count>())
                            as i32;
                        if total_comparisons == 0 {
                            return Err(PopgenError::EmptySiteCounts);
                        }

                        let num_homozygous = (0..max(s1.counts().len(), s2.counts().len()))
                            .map(|variant_num| {
                                // how many homozygous pairs?
                                s1.counts().get(variant_num).unwrap_or(&0)
                                    * s2.counts().get(variant_num).unwrap_or(&0)
                            })
                            .sum::<i64>();

                        Ok(1. - num_homozygous as f64 / (total_comparisons as f64))
                    })
                    .sum::<Result<f64, PopgenError>>()?;

                self.pi_b.0 += weight * existing_pop_weight * divergence_ij;
                self.pi_b.1 += weight * existing_pop_weight;

                PopgenResult::Ok(divergence_ij)
            },
        ))?;

        self.sample_sets.push((sample_set_num, weight));
        Ok(())
    }

    /// Stream selected sample sets of a [`SampleAlleleCounts`] into a computation of [`FStatistics`].
    ///
    /// Sample sets are both selected for inclusion/exclusion and assigned a weight using the input `pred`, which is called with the index of a sample set.
    /// The newly created struct immutably borrows from `self`.
    /// # Errors
    /// - If no sample sets are selected for inclusion.
    /// - If any sample set selected for inclusion has no sites or if any site on that sample set has zero present or total alleles.
    pub fn from_sample_sets(
        sample_sets: &SampleAlleleCounts,
        mut pred: impl FnMut(usize) -> Option<f64>,
    ) -> Result<Self, PopgenError> {
        let mut ret = Self::new();

        let mut any = false;
        for pop_i in 0..sample_sets.num_sample_sets() {
            if let Some(weight) = pred(pop_i) {
                ret.add_sample_set(sample_sets, pop_i, weight)?;
                any = true;
            }
        }

        if !any {
            return Err(PopgenError::CalculationError);
        }

        Ok(ret)
    }

    ///.The two halves of the fraction [`Self::pi_s`].
    pub fn pi_s_parts(&self) -> (f64, f64) {
        self.pi_s
    }

    ///.The two halves of the fraction [`Self::pi_b`].
    pub fn pi_b_parts(&self) -> (f64, f64) {
        self.pi_b
    }

    /// The total diversity of these sample sets as defined by Charlesworth (1998) equations 1a and 2.
    pub fn pi_t(&self) -> f64 {
        let (pi_s_unweighted, _) = self.pi_s_parts();
        let (pi_b_unweighted, _) = self.pi_b_parts();
        pi_s_unweighted + 2. * pi_b_unweighted
    }

    /// The diversity of each sample set against itself as defined by Charlesworth (1998) equation 1b.
    /// [`None`] if no sample sets have been added so this fraction is undefined.
    pub fn pi_s(&self) -> Option<f64> {
        let pi_s = self.pi_s_parts();
        match pi_s.1 {
            0. => None,
            denom => Some(pi_s.0 / denom),
        }
    }

    /// The diversity between distinct sample sets as defined by Charlesworth (1998) equation 1c.
    /// [`None`] if no sample sets have been added so this fraction is undefined.
    pub fn pi_b(&self) -> Option<f64> {
        let pi_b = self.pi_b_parts();
        match pi_b.1 {
            0. => None,
            denom => Some(pi_b.0 / denom),
        }
    }

    /// As defined before equation 2.
    /// Calculated as pi_B - pi_S, from Charlesworth's pi_S + pi_D = pi_B.
    /// [`None`] if any of the required terms is undefined.
    pub fn pi_d(&self) -> Option<f64> {
        self.pi_b().zip(self.pi_s()).map(|(b, s)| b - s)
    }

    // pi_(T-S) is done fastest as pi_T - pi_S instead of with pi_D as in eqn 2b

    /// F_ST as defined by [Weir and Cockerham (1984)](https://doi.org/10.1111/j.1558-5646.1984.tb05657.x).
    ///
    /// In scikit-allel and sgkit, this is known by its equivalent formulation in [Hudson, Slatkin, and Maddison (1992)](https://doi.org/10.1093/genetics/132.2.583).
    /// [`None`] if any of the required terms is undefined.
    pub fn weir_cockerham(&self) -> Option<WeirCockerhamFst> {
        // eqn 3a
        self.pi_d()
            .zip(self.pi_s())
            .map(|(d, s)| d / (s + d))
            .map(WeirCockerhamFst)
    }

    /// F_ST as defined by [Slatkin (1993)](https://doi.org/10.1111/j.1558-5646.1993.tb01215.x).
    /// [`None`] if any of the required terms is undefined.
    pub fn slatkin(&self) -> Option<SlatkinFst> {
        // eqn 3b
        self.pi_d()
            .zip(self.pi_s())
            .map(|(d, s)| d / (2. * s + d))
            .map(SlatkinFst)
    }

    /// F_ST as defined by [Hudson, Boos, and Kaplan (1992)](https://doi.org/10.1093/oxfordjournals.molbev.a040703).
    /// [`None`] if any of the required terms is undefined.
    pub fn hudson_boos_kaplan(&self) -> Option<HudsonBoosKaplanFst> {
        Some(self.pi_t())
            .zip(self.pi_s())
            .map(|(t, s)| (t - s) / t)
            .map(HudsonBoosKaplanFst)
    }

    fn internal_index_for(&self, sample_set: usize) -> Option<usize> {
        match self.sample_sets.len() {
            0..100 => self.sample_sets.iter().position(|(p, _w)| p == &sample_set),
            _more => self
                .sample_sets
                .binary_search_by_key(&sample_set, |(p, _w)| *p)
                .ok(),
        }
    }

    /// Get the diversity of this sample set among its samples.
    /// The sample set number must follow the indexes of sample sets used to create this type.
    ///
    /// # Errors
    ///
    //// * If `sample_set` is out of range, return [`PopgenError::InvalidSampleSet`]
    pub fn pi_within(&self, sample_set: usize) -> PopgenResult<Diversity> {
        Ok(Diversity(
            self.diversity_within[self
                .internal_index_for(sample_set)
                .ok_or(PopgenError::InvalidSampleSet)?],
        ))
    }

    /// Get the [`Diversity`] of these two sample sets, comparing a sample from one against a sample from the other.
    /// The sample set numbers must follow the indexes of sample sets used to create this type.
    ///
    /// # Errors
    ///
    /// * If `sample_set1` or `sample_set2` is out of range, return [`PopgenError::InvalidSampleSet`]
    pub fn pi_between(&self, sample_set1: usize, sample_set2: usize) -> PopgenResult<Divergence> {
        Ok(Divergence(
            *self.divergence_between.get(
                self.internal_index_for(sample_set1)
                    .ok_or(PopgenError::InvalidSampleSet)?,
                self.internal_index_for(sample_set2)
                    .ok_or(PopgenError::InvalidSampleSet)?,
            ),
        ))
    }

    /// Calculate F2(sample_set1, sample_set2).
    /// The sample set numbers must follow the indexes of sample sets used to create this type.
    ///
    /// We follow Equation 17 from
    /// [Peter, 2016](https://pubmed.ncbi.nlm.nih.gov/26857625/).
    ///
    /// # Errors
    ///
    /// * If `sample_set1` or `sample_set2` is out of range, return [`PopgenError::InvalidSampleSet`]
    pub fn f2(&self, sample_set1: usize, sample_set2: usize) -> Result<F2, PopgenError> {
        let sample_set1_internal = self
            .internal_index_for(sample_set1)
            .ok_or(PopgenError::InvalidSampleSet)?;
        let sample_set2_internal = self
            .internal_index_for(sample_set2)
            .ok_or(PopgenError::InvalidSampleSet)?;

        let divergence_12 = self
            .divergence_between
            .get(sample_set1_internal, sample_set2_internal);
        let diversity_11 = self
            .diversity_within
            .get(sample_set1_internal)
            .ok_or(PopgenError::InvalidSampleSet)?;
        let diversity_22 = self
            .diversity_within
            .get(sample_set2_internal)
            .ok_or(PopgenError::InvalidSampleSet)?;
        Ok(F2(divergence_12 - (diversity_11 + diversity_22) / 2.))
    }

    /// Calculate F3(sample_set1; sample_set2, sample_set3).
    /// The sample set numbers must follow the indexes of sample sets used to create this type.
    ///
    /// We follow Equation 20b from
    /// [Peter, 2016](https://pubmed.ncbi.nlm.nih.gov/26857625/),
    /// with some change of notation.
    /// He writes F3(sample set X; sample set 1, sample set2).
    ///
    /// Originally due to Reich 2009 (as cited in Peter).
    ///
    /// # Errors
    ///
    /// * If any sample set index is out of range, return [`PopgenError::InvalidSampleSet`]
    pub fn f3(
        &self,
        sample_set1: usize,
        sample_set2: usize,
        sample_set3: usize,
    ) -> Result<F3, PopgenError> {
        let a = f64::from(self.f2(sample_set1, sample_set2)?);
        let b = f64::from(self.f2(sample_set1, sample_set3)?);
        let c = f64::from(self.f2(sample_set2, sample_set3)?);
        Ok(F3((a + b - c) / 2.))
    }

    /// Calculate F4(sample_set1, sample_set2; sample_set3, sample_set4).
    /// The sample set numbers must follow the indexes of sample sets used to create this type.
    ///
    /// We follow Equation 24b from
    /// [Peter, 2016](https://pubmed.ncbi.nlm.nih.gov/26857625/).
    ///
    /// Originally due to Reich 2009 (as cited in Peter).
    ///
    /// # Errors
    ///
    /// * If any sample set index is out of range, return [`PopgenError::InvalidSampleSet`]
    pub fn f4(
        &self,
        sample_set1: usize,
        sample_set2: usize,
        sample_set3: usize,
        sample_set4: usize,
    ) -> Result<F4, PopgenError> {
        let a = f64::from(self.f2(sample_set1, sample_set4)?);
        let b = f64::from(self.f2(sample_set2, sample_set3)?);
        let c = f64::from(self.f2(sample_set1, sample_set3)?);
        let d = f64::from(self.f2(sample_set2, sample_set4)?);
        Ok(F4((a + b - c - d) / 2.))
    }
}

/// The mean number of pairwise differences between two sample sets.
///
/// Values are obtained via [`FStatistics::pi_between`]
#[derive(Debug, Copy, Clone, Default, PartialEq, PartialOrd)]
#[repr(transparent)]
pub struct Divergence(f64);

f64_stat_newtype_trait_impls!(Divergence);

/// The F2 statistic
///
/// Values are obtained via [`FStatistics::f2`]
#[derive(Debug, Copy, Clone, Default, PartialEq, PartialOrd)]
#[repr(transparent)]
pub struct F2(f64);

f64_stat_newtype_trait_impls!(F2);

/// The F3 statistic
///
/// Values are obtained via [`FStatistics::f3`]
#[derive(Debug, Copy, Clone, Default, PartialEq, PartialOrd)]
#[repr(transparent)]
pub struct F3(f64);

f64_stat_newtype_trait_impls!(F3);

/// The F4 statistic
///
/// Values are obtained via [`FStatistics::f4`]
#[derive(Debug, Copy, Clone, Default, PartialEq, PartialOrd)]
#[repr(transparent)]
pub struct F4(f64);

f64_stat_newtype_trait_impls!(F4);

/// F_ST as defined by [Slatkin (1993)](https://doi.org/10.1111/j.1558-5646.1993.tb01215.x).
/// Values are generated by [`FStatistics::slatkin`]
#[derive(Debug, Copy, Clone, Default, PartialEq, PartialOrd)]
#[repr(transparent)]
pub struct SlatkinFst(f64);
f64_stat_newtype_trait_impls!(SlatkinFst);

/// F_ST as defined by [Weir and Cockerham (1984)](https://doi.org/10.1111/j.1558-5646.1984.tb05657.x).
/// Values are generated by [`FStatistics::weir_cockerham`]
#[derive(Debug, Copy, Clone, Default, PartialEq, PartialOrd)]
#[repr(transparent)]
pub struct WeirCockerhamFst(f64);
f64_stat_newtype_trait_impls!(WeirCockerhamFst);

/// F_ST as defined by [Hudson, Boos, and Kaplan (1992)](https://doi.org/10.1093/oxfordjournals.molbev.a040703).
/// Values are generated by [`FStatistics::hudson_boos_kaplan`]
#[derive(Debug, Copy, Clone, Default, PartialEq, PartialOrd)]
#[repr(transparent)]
pub struct HudsonBoosKaplanFst(f64);
f64_stat_newtype_trait_impls!(HudsonBoosKaplanFst);

#[test]
fn test_large_internal_index_sorted_sample_set_ids() {
    let mut sample_sets = vec![];
    for i in 0..200 {
        sample_sets.push((i, 1.));
    }
    let fstats = FStatistics {
        sample_sets,
        // None of the rest matter
        diversity_within: vec![],
        pi_s: (f64::NAN, f64::NAN),
        divergence_between: StrictlyLowerTriangular::<f64>::new(),
        pi_b: (f64::NAN, f64::NAN),
    };

    for i in 0..200 {
        assert_eq!(fstats.internal_index_for(i).unwrap(), i);
    }
}

// This test violates an invariant.
// In our public API, only from_sample_sets (currently) calls
// add_sample_set.
// The pub fn iterates over the sample sets in order stored
// in SampleAlleleCounts instances.
// By forcing construction of FStatistics with unordered sample set
// indexes, the internal binary search will fail, returning None
// and this test will panic.
// This test serves as a guard in case internal details change
// in the future.
#[test]
#[should_panic]
fn test_large_internal_index_unsorted_sample_set_ids() {
    let mut sample_sets = vec![];
    for i in 100..200 {
        sample_sets.push((i, 1.));
    }
    assert_eq!(sample_sets.iter().filter(|(i, _)| *i == 100).count(), 1);
    for i in 0..100 {
        sample_sets.push((i, 1.));
    }
    assert_eq!(sample_sets.len(), 200);
    let fstats = FStatistics {
        sample_sets: sample_sets.clone(),
        // None of the rest matter
        diversity_within: vec![],
        pi_s: (f64::NAN, f64::NAN),
        divergence_between: StrictlyLowerTriangular::<f64>::new(),
        pi_b: (f64::NAN, f64::NAN),
    };

    for i in 0..200 {
        let expected = sample_sets.iter().position(|(j, _)| *j == i).unwrap();
        assert_eq!(fstats.internal_index_for(i).unwrap(), expected);
    }
}
