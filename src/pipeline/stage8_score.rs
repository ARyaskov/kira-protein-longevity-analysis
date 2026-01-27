use serde_json::json;

use crate::model::{
    Environment, ExposureFeatures, HotspotSegment, NormalizedProtein, PhFeatures, ProteinResult,
    Reason, ResidueDetail, ResidueHotspot, RobustnessSummary, RosFeatures, StrainFeatures,
    TempFeatures, constants,
};
use crate::pipeline::clamp01;

pub fn run(
    protein: &NormalizedProtein,
    _contacts: &crate::model::ContactFeatures,
    exposure: &ExposureFeatures,
    strain: &StrainFeatures,
    ph: &PhFeatures,
    ros: &RosFeatures,
    temp: &TempFeatures,
    env: &Environment,
) -> ProteinResult {
    let length = protein.positions.len();
    let chains = protein.structure.chains.len();

    let packing_risk = 1.0 - exposure.core_packing;
    let exposed_risk = exposure.exposed_hydrophobic_load;
    let strain_risk = strain.strain_index;
    let salt_bridge_loss_fraction = if ph.salt_bridge_total > 0 {
        ph.salt_bridge_lost as f32 / ph.salt_bridge_total as f32
    } else {
        0.0
    };
    let ph_risk = ph.electrostatic_risk.max(salt_bridge_loss_fraction);
    let ros_risk = ros.ros_risk;
    let temp_risk = temp.temp_risk;

    let weighted_risk = constants::WEIGHT_PACKING * packing_risk
        + constants::WEIGHT_EXPOSED * exposed_risk
        + constants::WEIGHT_STRAIN * strain_risk
        + constants::WEIGHT_PH * ph_risk
        + constants::WEIGHT_ROS * ros_risk
        + constants::WEIGHT_TEMP * temp_risk;

    let robustness = clamp01(1.0 - weighted_risk);

    let ros_neutral = ros.exposed_oxidation_fraction * constants::ROS_NORMAL_SCALE;
    let ph_risk_neutral = if (env.ph - 7.4).abs() < 1e-3 {
        ph_risk
    } else {
        0.0
    };
    let weighted_risk_neutral = constants::WEIGHT_PACKING * packing_risk
        + constants::WEIGHT_EXPOSED * exposed_risk
        + constants::WEIGHT_STRAIN * strain_risk
        + constants::WEIGHT_PH * ph_risk_neutral
        + constants::WEIGHT_ROS * ros_neutral
        + constants::WEIGHT_TEMP * temp.temp_risk_base;
    let robustness_neutral = clamp01(1.0 - weighted_risk_neutral);
    let delta_vs_neutral = robustness - robustness_neutral;

    let verdict = if robustness >= 0.70 {
        "ACCEPT"
    } else if robustness >= 0.45 {
        "REVIEW"
    } else {
        "REJECT"
    };

    let mut reasons = Vec::new();
    reasons.push(reason(
        "packing:low_core_packing",
        packing_risk,
        constants::WEIGHT_PACKING,
    ));
    reasons.push(reason(
        "surface:exposed_hydrophobic_load",
        exposed_risk,
        constants::WEIGHT_EXPOSED,
    ));
    reasons.push(reason(
        "strain:high_turn_strain",
        strain_risk,
        constants::WEIGHT_STRAIN,
    ));
    reasons.push(Reason {
        tag: "ph:risk_combined".to_string(),
        value: ph_risk,
        details: Some(json!({
            "electrostatic_risk": ph.electrostatic_risk,
            "salt_bridge_loss_fraction": salt_bridge_loss_fraction,
            "contribution": ph_risk * constants::WEIGHT_PH,
        })),
    });
    let lost_fraction = salt_bridge_loss_fraction;
    reasons.push(Reason {
        tag: "ph:salt_bridge_loss".to_string(),
        value: lost_fraction,
        details: Some(json!({"lost": ph.salt_bridge_lost, "total": ph.salt_bridge_total})),
    });
    reasons.push(reason(
        "ros:oxidation_exposed",
        ros_risk,
        constants::WEIGHT_ROS,
    ));
    reasons.push(reason(
        "temp:sensitivity",
        temp_risk,
        constants::WEIGHT_TEMP,
    ));

    reasons.sort_by(|a, b| {
        let ca = a
            .details
            .as_ref()
            .and_then(|v| v.get("contribution"))
            .and_then(|v| v.as_f64())
            .unwrap_or(0.0);
        let cb = b
            .details
            .as_ref()
            .and_then(|v| v.get("contribution"))
            .and_then(|v| v.as_f64())
            .unwrap_or(0.0);
        cb.partial_cmp(&ca)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.tag.cmp(&b.tag))
    });

    let (residues, hotspots_topk, hotspot_segments) =
        fragility_outputs(protein, exposure, strain, ph, ros, env);

    let mut final_verdict = verdict.to_string();
    let mut final_robustness = robustness;
    if insufficient_atoms(protein) {
        final_verdict = "REVIEW".to_string();
        final_robustness = final_robustness.min(0.44);
        reasons.insert(
            0,
            Reason {
                tag: "input:insufficient_atoms".to_string(),
                value: 1.0,
                details: None,
            },
        );
    }

    ProteinResult {
        protein_id: protein.structure.id.clone(),
        length,
        chains,
        robustness: RobustnessSummary {
            score: final_robustness,
            delta_vs_neutral,
            verdict: final_verdict,
        },
        reasons,
        hotspots_topk,
        hotspot_segments,
        residues,
    }
}

fn reason(tag: &str, value: f32, weight: f32) -> Reason {
    Reason {
        tag: tag.to_string(),
        value,
        details: Some(json!({"contribution": value * weight})),
    }
}

fn insufficient_atoms(protein: &NormalizedProtein) -> bool {
    let mut missing = 0usize;
    let mut total = 0usize;
    for chain in &protein.structure.chains {
        for residue in &chain.residues {
            total += 1;
            if residue.is_missing {
                missing += 1;
            }
        }
    }
    total < 10 || missing as f32 / total.max(1) as f32 > 0.5
}

fn fragility_outputs(
    protein: &NormalizedProtein,
    exposure: &ExposureFeatures,
    strain: &StrainFeatures,
    ph: &PhFeatures,
    ros: &RosFeatures,
    env: &Environment,
) -> (Vec<ResidueDetail>, Vec<ResidueHotspot>, Vec<HotspotSegment>) {
    let mut residues = Vec::with_capacity(protein.positions.len());
    let mut fragility_scores = Vec::with_capacity(protein.positions.len());

    let ros_scale = match env.ros {
        crate::model::RosLevel::Low => constants::ROS_LOW_SCALE,
        crate::model::RosLevel::Normal => constants::ROS_NORMAL_SCALE,
        crate::model::RosLevel::High => constants::ROS_HIGH_SCALE,
    };

    for (idx, residue_ref) in protein.residue_refs.iter().enumerate() {
        let residue =
            &protein.structure.chains[residue_ref.chain_index].residues[residue_ref.residue_index];
        let mut frag = 0.0f32;
        frag += 0.25 * (1.0 - exposure.local_packing_score[idx]);
        if exposure.exposed_hydrophobe[idx] {
            frag += 0.15;
        }
        frag += 0.2 * strain.strain_local[idx];
        if ros.oxidation_prone[idx] && exposure.exposure_estimate[idx] > 0.6 {
            frag += 0.15 * ros_scale;
        }
        if ph.salt_bridge_lost_involved[idx] {
            frag += 0.1;
        }
        if ph.frustration_hotspot[idx] {
            frag += 0.15;
        }
        frag = clamp01(frag);

        let mut flags = Vec::new();
        if ros.oxidation_prone[idx] {
            flags.push("oxidation_prone".to_string());
        }
        if ros.deamidation_prone[idx] {
            flags.push("deamidation_prone".to_string());
        }
        if exposure.exposed_hydrophobe[idx] {
            flags.push("exposed_hydrophobe".to_string());
        }
        if ph.salt_bridge_lost_involved[idx] {
            flags.push("salt_bridge_loss".to_string());
        }
        if ph.frustration_hotspot[idx] {
            flags.push("electrostatic_frustration_hotspot".to_string());
        }
        residues.push(ResidueDetail {
            chain: protein.structure.chains[residue_ref.chain_index].id.clone(),
            res_idx: residue.idx,
            aa: residue.aa.to_1letter(),
            fragility: frag,
            flags: flags.clone(),
        });
        fragility_scores.push((idx, frag, flags));
    }

    let mut sorted = fragility_scores.clone();
    sorted.sort_by(|a, b| {
        b.1.partial_cmp(&a.1)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.0.cmp(&b.0))
    });
    let mut hotspots_topk = Vec::new();
    for (idx, frag, flags) in sorted.into_iter().take(constants::HOTSPOT_TOPK) {
        let residue_ref = protein.residue_refs[idx];
        let residue =
            &protein.structure.chains[residue_ref.chain_index].residues[residue_ref.residue_index];
        hotspots_topk.push(ResidueHotspot {
            chain: protein.structure.chains[residue_ref.chain_index].id.clone(),
            res_idx: residue.idx,
            aa: residue.aa.to_1letter(),
            fragility: frag,
            flags,
        });
    }

    let mut hotspot_segments = Vec::new();
    for (chain_idx, chain) in protein.structure.chains.iter().enumerate() {
        let start = protein.chain_offsets[chain_idx];
        let end = start + chain.residues.len();
        let mut seg_start: Option<usize> = None;
        let mut seg_max = 0.0f32;
        let mut tags = Vec::new();
        for i in start..end {
            let (_, frag, ref flags) = fragility_scores[i];
            if frag >= constants::HOTSPOT_THRESHOLD {
                if seg_start.is_none() {
                    seg_start = Some(i);
                    seg_max = frag;
                    tags.clear();
                } else {
                    seg_max = seg_max.max(frag);
                }
                if flags.iter().any(|f| f == "exposed_hydrophobe")
                    && !tags.contains(&"surface_patch".to_string())
                {
                    tags.push("surface_patch".to_string());
                }
                if flags.iter().any(|f| f == "oxidation_prone")
                    && !tags.contains(&"ros_sensitive".to_string())
                {
                    tags.push("ros_sensitive".to_string());
                }
            } else if let Some(s) = seg_start {
                let start_ref = protein.residue_refs[s];
                let end_ref = protein.residue_refs[i - 1];
                hotspot_segments.push(HotspotSegment {
                    chain: protein.structure.chains[start_ref.chain_index].id.clone(),
                    start: protein.structure.chains[start_ref.chain_index].residues
                        [start_ref.residue_index]
                        .idx,
                    end: protein.structure.chains[end_ref.chain_index].residues
                        [end_ref.residue_index]
                        .idx,
                    max_fragility: seg_max,
                    tags: tags.clone(),
                });
                seg_start = None;
            }
        }
        if let Some(s) = seg_start {
            let start_ref = protein.residue_refs[s];
            let end_ref = protein.residue_refs[end - 1];
            hotspot_segments.push(HotspotSegment {
                chain: protein.structure.chains[start_ref.chain_index].id.clone(),
                start: protein.structure.chains[start_ref.chain_index].residues
                    [start_ref.residue_index]
                    .idx,
                end: protein.structure.chains[end_ref.chain_index].residues[end_ref.residue_index]
                    .idx,
                max_fragility: seg_max,
                tags: tags.clone(),
            });
        }
    }

    (residues, hotspots_topk, hotspot_segments)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{
        AminoAcid, Chain, ContactFeatures, Environment, ExposureFeatures, NormalizedProtein,
        PhFeatures, ProteinStructure, Residue, ResidueRef, RosFeatures, RosLevel, SoaPositions,
        StrainFeatures, TempFeatures, Vec3,
    };

    fn dummy_protein() -> NormalizedProtein {
        let mut residues = Vec::new();
        let mut positions = Vec::new();
        let mut positions_ca = Vec::new();
        let mut residue_refs = Vec::new();

        for i in 0..12 {
            residues.push(Residue {
                idx: i as i32 + 1,
                aa: AminoAcid::Ala,
                atom_ca: Vec3 {
                    x: i as f32,
                    y: 0.0,
                    z: 0.0,
                },
                atom_cb: Some(Vec3 {
                    x: i as f32 + 0.5,
                    y: 0.0,
                    z: 0.0,
                }),
                atom_n: None,
                atom_c: None,
                is_missing: false,
            });
            positions.push(Vec3 {
                x: i as f32 + 0.5,
                y: 0.0,
                z: 0.0,
            });
            positions_ca.push(Vec3 {
                x: i as f32,
                y: 0.0,
                z: 0.0,
            });
            residue_refs.push(ResidueRef {
                chain_index: 0,
                residue_index: i,
            });
        }

        let chain = Chain {
            id: "A".to_string(),
            residues,
        };
        let structure = ProteinStructure {
            id: "test".to_string(),
            chains: vec![chain],
        };
        NormalizedProtein {
            structure,
            positions: positions.clone(),
            positions_ca,
            residue_refs,
            chain_offsets: vec![0],
            soa: SoaPositions::new(&positions),
        }
    }

    #[test]
    fn test_reason_ordering_by_contribution() {
        let protein = dummy_protein();
        let contacts = ContactFeatures {
            local_contact_count: vec![0; 12],
            neighbor_count_large: vec![0; 12],
        };
        let exposure = ExposureFeatures {
            exposure_estimate: vec![1.0; 12],
            exposed_hydrophobe: vec![false; 12],
            local_packing_score: vec![0.0; 12],
            core_packing: 0.0,
            exposed_hydrophobic_load: 0.0,
        };
        let strain = StrainFeatures {
            strain_local: vec![0.0; 12],
            strain_index: 0.0,
        };
        let ph = PhFeatures {
            ionizable: vec![None; 12],
            base_charge_neutral: vec![0; 12],
            predicted_charge: vec![0; 12],
            electrostatic_delta_e: vec![0.0; 12],
            frustration_hotspot: vec![false; 12],
            salt_bridge_total: 0,
            salt_bridge_lost: 0,
            salt_bridge_lost_weighted: 0.0,
            salt_bridge_lost_involved: vec![false; 12],
            electrostatic_risk: 0.0,
        };
        let ros = RosFeatures {
            oxidation_prone: vec![false; 12],
            deamidation_prone: vec![false; 12],
            exposed_oxidation_fraction: 0.0,
            ros_risk: 0.0,
        };
        let temp = TempFeatures {
            temp_risk: 0.0,
            temp_risk_base: 0.0,
        };
        let env = Environment {
            ph: 7.4,
            ros: RosLevel::Normal,
            temp_c: 37.0,
        };

        let result = run(
            &protein, &contacts, &exposure, &strain, &ph, &ros, &temp, &env,
        );
        assert_eq!(
            result.reasons.first().unwrap().tag,
            "packing:low_core_packing"
        );
    }
}
