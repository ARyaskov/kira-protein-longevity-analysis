mod common;

use kira_protein_longevity_analysis::model::{
    ContactFeatures, Environment, ExposureFeatures, PhFeatures, RosFeatures, RosLevel,
    StrainFeatures, TempFeatures,
};
use kira_protein_longevity_analysis::pipeline::stage3_exposure;
use kira_protein_longevity_analysis::pipeline::stage5_ph_electrostatics::{
    self, PKA_ASP, PKA_LYS, acid_charge, base_charge,
};
use kira_protein_longevity_analysis::pipeline::stage8_score;

#[test]
fn exposure_is_monotone_in_neighbour_count() {
    let protein = common::linear_alanine(3);
    let contacts = ContactFeatures {
        local_contact_count: vec![0, 0, 0],
        neighbor_count_large: vec![1, 5, 10],
    };
    let exposure = stage3_exposure::run(&protein, &contacts);
    assert!(exposure.exposure_estimate[0] > exposure.exposure_estimate[1]);
    assert!(exposure.exposure_estimate[1] > exposure.exposure_estimate[2]);
}

#[test]
fn acid_sidechain_charge_decreases_with_ph() {
    let q_low = acid_charge(PKA_ASP, 2.0, false);
    let q_mid = acid_charge(PKA_ASP, 4.0, false);
    let q_high = acid_charge(PKA_ASP, 7.0, false);
    assert!(q_low > q_mid);
    assert!(q_mid > q_high);
}

#[test]
fn base_sidechain_charge_decreases_with_ph() {
    let q_low = base_charge(PKA_LYS, 6.0, false);
    let q_mid = base_charge(PKA_LYS, 9.0, false);
    let q_high = base_charge(PKA_LYS, 11.0, false);
    assert!(q_low > q_mid);
    assert!(q_mid > q_high);
}

#[test]
fn salt_bridge_loss_detected_at_acidic_ph() {
    let protein = common::lys_asp_pair();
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
    let ph = stage5_ph_electrostatics::run(&protein, &contacts, &exposure, 3.0);
    assert!(ph.salt_bridge_total > 0);
    assert!(ph.salt_bridge_lost > 0);
    assert!(ph.salt_bridge_lost_weighted > 0.0);
}

#[test]
fn reasons_are_ordered_by_contribution() {
    let protein = common::linear_alanine(12);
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

    let result = stage8_score::run(
        &protein, &contacts, &exposure, &strain, &ph, &ros, &temp, &env,
    );
    assert_eq!(
        result.reasons.first().unwrap().tag,
        "packing:low_core_packing"
    );
}
