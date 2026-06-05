use crate::model::{
    AminoAcid, ContactFeatures, ExposureFeatures, IonizableType, NormalizedProtein, PhFeatures,
    constants,
};
use crate::pipeline::clamp01;
use crate::pipeline::grid::Grid;
use std::f32::consts::LN_10;

pub fn run(
    protein: &NormalizedProtein,
    contacts: &ContactFeatures,
    exposure: &ExposureFeatures,
    ph: f32,
) -> PhFeatures {
    let charges = assign_charges(protein, exposure, ph);

    // One grid at the wider cutoff serves both passes (5 Å pairs ⊂ 10 Å pairs).
    let mut grid = Grid::new(constants::ELECTROSTATIC_CUTOFF);
    grid.build(&protein.positions);
    let mut candidates: Vec<u32> = Vec::with_capacity(128);

    let (salt_bridge_total_strength, salt_bridge_loss_strength, salt_bridge_lost_involved) =
        compute_salt_bridge_loss(
            protein,
            &grid,
            &mut candidates,
            &charges.charge_neutral,
            &charges.charge_current,
        );
    let (electrostatic_delta_e, frustration_hotspot) = compute_electrostatic_delta(
        protein,
        &grid,
        &mut candidates,
        contacts,
        exposure,
        &charges.ionizable,
        &charges.charge_neutral,
        &charges.charge_current,
    );
    let electrostatic_risk = electrostatic_risk(
        exposure,
        &charges.ionizable,
        &charges.charge_neutral,
        &charges.charge_current,
    );

    let scale = 1000.0f32;
    let salt_bridge_total = (salt_bridge_total_strength * scale).round() as usize;
    let salt_bridge_lost = (salt_bridge_loss_strength * scale).round() as usize;
    let salt_bridge_lost_weighted = salt_bridge_loss_strength;

    PhFeatures {
        ionizable: charges.ionizable,
        base_charge_neutral: charges.base_charge_neutral,
        predicted_charge: charges.predicted_charge,
        electrostatic_delta_e,
        frustration_hotspot,
        salt_bridge_total,
        salt_bridge_lost,
        salt_bridge_lost_weighted,
        salt_bridge_lost_involved,
        electrostatic_risk,
    }
}

struct ChargeProfile {
    ionizable: Vec<Option<IonizableType>>,
    base_charge_neutral: Vec<i8>,
    predicted_charge: Vec<i8>,
    charge_neutral: Vec<f32>,
    charge_current: Vec<f32>,
}

fn assign_charges(
    protein: &NormalizedProtein,
    exposure: &ExposureFeatures,
    ph: f32,
) -> ChargeProfile {
    let n = protein.positions.len();
    let mut ionizable = vec![None; n];
    let mut base_charge_neutral = vec![0i8; n];
    let mut predicted_charge = vec![0i8; n];
    let mut charge_neutral = vec![0.0f32; n];
    let mut charge_current = vec![0.0f32; n];

    let (is_n_term, is_c_term) = terminal_flags(protein, n);

    for i in 0..n {
        let aa = protein.aa_seq[i];
        let buried = exposure.exposure_estimate[i] < constants::BURIED_THRESHOLD;
        let mut charge0 = sidechain_charge(aa, 7.4, buried);
        let mut charge1 = sidechain_charge(aa, ph, buried);

        if is_n_term[i] {
            charge0 += base_charge(PKA_N_TERM, 7.4, buried);
            charge1 += base_charge(PKA_N_TERM, ph, buried);
        }
        if is_c_term[i] {
            charge0 += acid_charge(PKA_C_TERM, 7.4, buried);
            charge1 += acid_charge(PKA_C_TERM, ph, buried);
        }

        charge_neutral[i] = charge0;
        charge_current[i] = charge1;
        base_charge_neutral[i] = quantize_charge(charge0);
        predicted_charge[i] = quantize_charge(charge1);

        ionizable[i] = ionizable_type(aa).or_else(|| {
            if is_n_term[i] {
                Some(IonizableType::Base)
            } else if is_c_term[i] {
                Some(IonizableType::Acid)
            } else {
                None
            }
        });
    }

    ChargeProfile {
        ionizable,
        base_charge_neutral,
        predicted_charge,
        charge_neutral,
        charge_current,
    }
}

fn terminal_flags(protein: &NormalizedProtein, n: usize) -> (Vec<bool>, Vec<bool>) {
    let mut is_n_term = vec![false; n];
    let mut is_c_term = vec![false; n];
    for (start, end) in protein.chain_ranges() {
        if start < end {
            is_n_term[start] = true;
            is_c_term[end - 1] = true;
        }
    }
    (is_n_term, is_c_term)
}

fn compute_salt_bridge_loss(
    protein: &NormalizedProtein,
    grid: &Grid,
    candidates: &mut Vec<u32>,
    charge_neutral: &[f32],
    charge_current: &[f32],
) -> (f32, f32, Vec<bool>) {
    let n = protein.positions.len();
    let cutoff = constants::SALT_BRIDGE_CUTOFF;
    let cutoff2 = cutoff * cutoff;
    let inv_cutoff = 1.0 / cutoff;

    let mut total_strength = 0.0f32;
    let mut loss_strength = 0.0f32;
    let mut lost_involved = vec![false; n];

    for i in 0..n {
        if charge_neutral[i] == 0.0 && charge_current[i] == 0.0 {
            continue;
        }
        grid.fill_candidates(protein.positions[i], candidates);
        let qn_i = charge_neutral[i];
        let qc_i = charge_current[i];
        for &j_raw in candidates.iter() {
            let j = j_raw as usize;
            if j <= i {
                continue;
            }
            let d2 = protein.positions[i].distance_squared(protein.positions[j]);
            if d2 > cutoff2 {
                continue;
            }
            let qn_j = charge_neutral[j];
            // Same-sign pair → no bridge; skip the sqrt.
            if qn_i * qn_j >= 0.0 {
                continue;
            }
            let d = d2.sqrt();
            let weight = 1.0 - d * inv_cutoff;
            let strength0 = qn_i.abs() * qn_j.abs() * weight;
            let qc_j = charge_current[j];
            let strength1 = if qc_i * qc_j < 0.0 {
                qc_i.abs() * qc_j.abs() * weight
            } else {
                0.0
            };
            total_strength += strength0;
            let loss = (strength0 - strength1).max(0.0);
            if loss > 0.0 {
                loss_strength += loss;
                lost_involved[i] = true;
                lost_involved[j] = true;
            }
        }
    }

    (total_strength, loss_strength, lost_involved)
}

fn compute_electrostatic_delta(
    protein: &NormalizedProtein,
    grid: &Grid,
    candidates: &mut Vec<u32>,
    contacts: &ContactFeatures,
    exposure: &ExposureFeatures,
    ionizable: &[Option<IonizableType>],
    charge_neutral: &[f32],
    charge_current: &[f32],
) -> (Vec<f32>, Vec<bool>) {
    let n = protein.positions.len();
    let mut electrostatic_delta_e = vec![0.0f32; n];
    let mut frustration_hotspot = vec![false; n];

    let cutoff2 = constants::ELECTROSTATIC_CUTOFF * constants::ELECTROSTATIC_CUTOFF;

    for i in 0..n {
        if ionizable[i].is_none() {
            continue;
        }
        grid.fill_candidates(protein.positions[i], candidates);
        let qn_i = charge_neutral[i];
        let qc_i = charge_current[i];
        let mut e_neutral = 0.0f32;
        let mut e_env = 0.0f32;
        for &j_raw in candidates.iter() {
            let j = j_raw as usize;
            if j == i {
                continue;
            }
            let d2 = protein.positions[i].distance_squared(protein.positions[j]);
            if d2 > cutoff2 {
                continue;
            }
            let d = d2.sqrt() + 1.0;
            let inv_d = 1.0 / d;
            e_neutral += qn_i * charge_neutral[j] * inv_d;
            e_env += qc_i * charge_current[j] * inv_d;
        }
        let delta = e_env - e_neutral;
        electrostatic_delta_e[i] = delta;
        if delta > constants::FRUSTRATION_THRESHOLD
            && (exposure.exposure_estimate[i] < constants::BURIED_THRESHOLD
                || contacts.local_contact_count[i] > constants::CONTACT_HIGH)
        {
            frustration_hotspot[i] = true;
        }
    }

    (electrostatic_delta_e, frustration_hotspot)
}

fn electrostatic_risk(
    exposure: &ExposureFeatures,
    ionizable: &[Option<IonizableType>],
    charge_neutral: &[f32],
    charge_current: &[f32],
) -> f32 {
    let mut sum_abs_delta = 0.0f32;
    let mut exposed_ionizable = 0usize;

    for i in 0..ionizable.len() {
        if ionizable[i].is_none() || exposure.exposure_estimate[i] < constants::BURIED_THRESHOLD {
            continue;
        }
        sum_abs_delta += (charge_current[i] - charge_neutral[i]).abs();
        exposed_ionizable += 1;
    }

    if exposed_ionizable > 0 {
        clamp01(sum_abs_delta / exposed_ionizable as f32)
    } else {
        0.0
    }
}

#[inline]
fn ionizable_type(aa: AminoAcid) -> Option<IonizableType> {
    match aa {
        AminoAcid::Asp | AminoAcid::Glu => Some(IonizableType::Acid),
        AminoAcid::Lys | AminoAcid::Arg => Some(IonizableType::Base),
        AminoAcid::His => Some(IonizableType::Histidine),
        AminoAcid::Tyr => Some(IonizableType::Tyrosine),
        AminoAcid::Cys => Some(IonizableType::Cysteine),
        _ => None,
    }
}

#[doc(hidden)]
pub const PKA_ASP: f32 = 3.9;
const PKA_GLU: f32 = 4.3;
const PKA_HIS: f32 = 6.0;
#[doc(hidden)]
pub const PKA_LYS: f32 = 10.5;
const PKA_ARG: f32 = 12.5;
const PKA_N_TERM: f32 = 8.0;
const PKA_C_TERM: f32 = 3.1;

#[inline]
fn sidechain_charge(aa: AminoAcid, ph: f32, buried: bool) -> f32 {
    match aa {
        AminoAcid::Asp => acid_charge(PKA_ASP, ph, buried),
        AminoAcid::Glu => acid_charge(PKA_GLU, ph, buried),
        AminoAcid::Lys => base_charge(PKA_LYS, ph, buried),
        AminoAcid::Arg => base_charge(PKA_ARG, ph, buried),
        AminoAcid::His => base_charge(PKA_HIS, ph, buried),
        AminoAcid::Tyr => acid_charge(10.1, ph, buried),
        AminoAcid::Cys => acid_charge(8.3, ph, buried),
        _ => 0.0,
    }
}

#[doc(hidden)]
#[inline]
pub fn acid_charge(pka: f32, ph: f32, buried: bool) -> f32 {
    let shift = if buried { 0.5 } else { 0.0 };
    let pka_eff = pka + shift;
    -1.0 / (1.0 + pow10(pka_eff - ph))
}

#[doc(hidden)]
#[inline]
pub fn base_charge(pka: f32, ph: f32, buried: bool) -> f32 {
    let shift = if buried { -0.5 } else { 0.0 };
    let pka_eff = pka + shift;
    1.0 / (1.0 + pow10(ph - pka_eff))
}

#[inline]
fn pow10(x: f32) -> f32 {
    (x * LN_10).exp()
}

#[inline]
fn quantize_charge(charge: f32) -> i8 {
    if charge >= 0.2 {
        1
    } else if charge <= -0.2 {
        -1
    } else {
        0
    }
}
