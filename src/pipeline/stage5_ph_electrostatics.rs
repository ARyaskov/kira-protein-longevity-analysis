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
    let n = protein.positions.len();
    let mut ionizable = vec![None; n];
    let mut base_charge_neutral = vec![0i8; n];
    let mut predicted_charge = vec![0i8; n];

    let mut charge_neutral = vec![0.0f32; n];
    let mut charge_current = vec![0.0f32; n];

    let mut is_n_term = vec![false; n];
    let mut is_c_term = vec![false; n];
    for (chain_idx, chain) in protein.structure.chains.iter().enumerate() {
        let start = protein.chain_offsets[chain_idx];
        let end = start + chain.residues.len();
        if start < end {
            is_n_term[start] = true;
            is_c_term[end - 1] = true;
        }
    }

    for i in 0..n {
        let residue = &protein.structure.chains[protein.residue_refs[i].chain_index].residues
            [protein.residue_refs[i].residue_index];
        let buried = exposure.exposure_estimate[i] < constants::BURIED_THRESHOLD;
        let mut charge0 = sidechain_charge(residue.aa, 7.4, buried);
        let mut charge1 = sidechain_charge(residue.aa, ph, buried);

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

        ionizable[i] = ionizable_type(residue.aa);
        if ionizable[i].is_none() {
            if is_n_term[i] {
                ionizable[i] = Some(IonizableType::Base);
            } else if is_c_term[i] {
                ionizable[i] = Some(IonizableType::Acid);
            }
        }
    }

    let mut grid = Grid::new(constants::SALT_BRIDGE_CUTOFF);
    grid.build(&protein.positions);

    let mut salt_bridge_total_strength = 0.0f32;
    let mut salt_bridge_loss_strength = 0.0f32;
    let mut salt_bridge_lost_involved = vec![false; n];

    for i in 0..n {
        if charge_neutral[i] == 0.0 && charge_current[i] == 0.0 {
            continue;
        }
        let key = grid.cell_key(protein.positions[i]);
        let candidates = grid.candidates(key);
        for &j in &candidates {
            if j <= i {
                continue;
            }
            let dx = protein.positions[i].x - protein.positions[j].x;
            let dy = protein.positions[i].y - protein.positions[j].y;
            let dz = protein.positions[i].z - protein.positions[j].z;
            let d2 = dx * dx + dy * dy + dz * dz;
            if d2 <= constants::SALT_BRIDGE_CUTOFF * constants::SALT_BRIDGE_CUTOFF {
                let d = d2.sqrt();
                let weight = distance_weight(d, constants::SALT_BRIDGE_CUTOFF);

                let qi0 = charge_neutral[i];
                let qj0 = charge_neutral[j];
                let qi1 = charge_current[i];
                let qj1 = charge_current[j];

                let strength0 = salt_bridge_strength(qi0, qj0, weight);
                let strength1 = salt_bridge_strength(qi1, qj1, weight);

                if strength0 > 0.0 {
                    salt_bridge_total_strength += strength0;
                    let loss = (strength0 - strength1).max(0.0);
                    if loss > 0.0 {
                        salt_bridge_loss_strength += loss;
                        salt_bridge_lost_involved[i] = true;
                        salt_bridge_lost_involved[j] = true;
                    }
                }
            }
        }
    }

    let mut electrostatic_delta_e = vec![0.0f32; n];
    let mut frustration_hotspot = vec![false; n];

    let mut grid_e = Grid::new(constants::ELECTROSTATIC_CUTOFF);
    grid_e.build(&protein.positions);

    for i in 0..n {
        if ionizable[i].is_none() {
            continue;
        }
        let key = grid_e.cell_key(protein.positions[i]);
        let candidates = grid_e.candidates(key);
        let mut e_neutral = 0.0f32;
        let mut e_env = 0.0f32;
        let qi_neutral = charge_neutral[i];
        let qi_env = charge_current[i];
        for &j in &candidates {
            if j == i {
                continue;
            }
            let dx = protein.positions[i].x - protein.positions[j].x;
            let dy = protein.positions[i].y - protein.positions[j].y;
            let dz = protein.positions[i].z - protein.positions[j].z;
            let d = (dx * dx + dy * dy + dz * dz).sqrt() + 1.0;
            let qj_neutral = charge_neutral[j];
            let qj_env = charge_current[j];
            e_neutral += qi_neutral * qj_neutral / d;
            e_env += qi_env * qj_env / d;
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

    // Electrostatic risk: average |delta charge| across solvent-accessible ionizable residues.
    // Using BURIED_THRESHOLD (not fully buried) keeps this sensitive on proteins with few
    // highly exposed charged residues, while remaining deterministic and O(n).
    let mut sum_abs_delta = 0.0f32;
    let mut exposed_ionizable = 0usize;
    for i in 0..n {
        if ionizable[i].is_none() {
            continue;
        }
        if exposure.exposure_estimate[i] < constants::BURIED_THRESHOLD {
            continue;
        }
        sum_abs_delta += (charge_current[i] - charge_neutral[i]).abs();
        exposed_ionizable += 1;
    }
    let electrostatic_risk = if exposed_ionizable > 0 {
        clamp01(sum_abs_delta / exposed_ionizable as f32)
    } else {
        0.0
    };

    let scale = 1000.0f32;
    let salt_bridge_total = (salt_bridge_total_strength * scale).round() as usize;
    let salt_bridge_lost = (salt_bridge_loss_strength * scale).round() as usize;
    let salt_bridge_lost_weighted = salt_bridge_loss_strength;

    PhFeatures {
        ionizable,
        base_charge_neutral,
        predicted_charge,
        electrostatic_delta_e,
        frustration_hotspot,
        salt_bridge_total,
        salt_bridge_lost,
        salt_bridge_lost_weighted,
        salt_bridge_lost_involved,
        electrostatic_risk,
    }
}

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

const PKA_ASP: f32 = 3.9;
const PKA_GLU: f32 = 4.3;
const PKA_HIS: f32 = 6.0;
const PKA_LYS: f32 = 10.5;
const PKA_ARG: f32 = 12.5;
const PKA_N_TERM: f32 = 8.0;
const PKA_C_TERM: f32 = 3.1;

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

fn acid_charge(pka: f32, ph: f32, buried: bool) -> f32 {
    let shift = if buried { 0.5 } else { 0.0 };
    let pka_eff = pka + shift;
    let frac = 1.0 / (1.0 + pow10(pka_eff - ph));
    -frac
}

fn base_charge(pka: f32, ph: f32, buried: bool) -> f32 {
    let shift = if buried { -0.5 } else { 0.0 };
    let pka_eff = pka + shift;
    let frac = 1.0 / (1.0 + pow10(ph - pka_eff));
    frac
}

fn pow10(x: f32) -> f32 {
    (x * LN_10).exp()
}

fn quantize_charge(charge: f32) -> i8 {
    if charge >= 0.2 {
        1
    } else if charge <= -0.2 {
        -1
    } else {
        0
    }
}

fn distance_weight(d: f32, cutoff: f32) -> f32 {
    if d >= cutoff { 0.0 } else { 1.0 - d / cutoff }
}

fn salt_bridge_strength(qi: f32, qj: f32, weight: f32) -> f32 {
    if qi * qj < 0.0 {
        (qi * qj).abs() * weight
    } else {
        0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_continuous_charge_monotonic_acid() {
        let q_low = acid_charge(PKA_ASP, 2.0, false);
        let q_mid = acid_charge(PKA_ASP, 4.0, false);
        let q_high = acid_charge(PKA_ASP, 7.0, false);
        assert!(q_low > q_mid);
        assert!(q_mid > q_high);
    }

    #[test]
    fn test_continuous_charge_monotonic_base() {
        let q_low = base_charge(PKA_LYS, 6.0, false);
        let q_mid = base_charge(PKA_LYS, 9.0, false);
        let q_high = base_charge(PKA_LYS, 11.0, false);
        assert!(q_low > q_mid);
        assert!(q_mid > q_high);
    }

    #[test]
    fn test_salt_bridge_loss_detected() {
        use crate::model::{
            AminoAcid, Chain, ContactFeatures, ExposureFeatures, NormalizedProtein,
            ProteinStructure, Residue, ResidueRef, SoaPositions, Vec3,
        };

        let residues = vec![
            Residue {
                idx: 1,
                aa: AminoAcid::Lys,
                atom_ca: Vec3 {
                    x: 0.0,
                    y: 0.0,
                    z: 0.0,
                },
                atom_cb: Some(Vec3 {
                    x: 1.5,
                    y: 0.0,
                    z: 0.0,
                }),
                atom_n: None,
                atom_c: None,
                is_missing: false,
            },
            Residue {
                idx: 2,
                aa: AminoAcid::Asp,
                atom_ca: Vec3 {
                    x: 4.0,
                    y: 0.0,
                    z: 0.0,
                },
                atom_cb: Some(Vec3 {
                    x: 5.5,
                    y: 0.0,
                    z: 0.0,
                }),
                atom_n: None,
                atom_c: None,
                is_missing: false,
            },
        ];
        let chain = Chain {
            id: "A".to_string(),
            residues,
        };
        let structure = ProteinStructure {
            id: "pair".to_string(),
            chains: vec![chain],
        };
        let positions = vec![
            Vec3 {
                x: 1.5,
                y: 0.0,
                z: 0.0,
            },
            Vec3 {
                x: 5.5,
                y: 0.0,
                z: 0.0,
            },
        ];
        let protein = NormalizedProtein {
            structure,
            positions: positions.clone(),
            positions_ca: positions.clone(),
            residue_refs: vec![
                ResidueRef {
                    chain_index: 0,
                    residue_index: 0,
                },
                ResidueRef {
                    chain_index: 0,
                    residue_index: 1,
                },
            ],
            chain_offsets: vec![0],
            soa: SoaPositions::new(&positions),
        };
        let contacts = ContactFeatures {
            local_contact_count: vec![0, 0],
            neighbor_count_large: vec![0, 0],
        };
        let exposure = ExposureFeatures {
            exposure_estimate: vec![0.2, 0.2],
            exposed_hydrophobe: vec![false, false],
            local_packing_score: vec![0.0, 0.0],
            core_packing: 0.0,
            exposed_hydrophobic_load: 0.0,
        };
        let ph = run(&protein, &contacts, &exposure, 3.0);
        assert!(ph.salt_bridge_total > 0);
        assert!(ph.salt_bridge_lost > 0);
        assert!(ph.salt_bridge_lost_weighted > 0.0);
    }
}
