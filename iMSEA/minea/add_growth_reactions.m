function model = add_growth_reactions(model,thermoData_Recon3,add_thermo)

    if nargin<3
        add_thermo=1;
    end
    protein_rxn = '0.38587 glu_L_c + 0.35261 asp_L_c + 0.50563 ala_L_c + 0.27942 asn_L_c + 0.046571 cys_L_c + 0.326 gln_L_c + 0.53889 gly_c + 0.39253 ser_L_c + 0.31269 thr_L_c + 0.59211 lys_L_c + 0.35926 arg_L_c + 0.15302 met_L_c + 0.12641 his_L_c + 0.15967 tyr_L_c + 0.28608 ile_L_c + 0.54554 leu_L_c + 0.013306 trp_L_c + 0.25947 phe_L_c + 0.41248 pro_L_c + 0.35261 val_L_c -> protein_c' ;
    lipid_rxn = '0.023315 pail_hs_c +  0.15446 pchol_hs_c + 0.055374 pe_hs_c + 0.020401 chsterol_c + 0.002914 pglyc_hs_c + 0.011658 clpn_hs_c +  0.005829 ps_hs_c + 0.017486 sphmyln_hs_c -> lipid_c' ;
    rna_rxn = '0.036117 gtp_c + 0.039036 ctp_c + 0.053446 utp_c + 0.0537 atp_c -> rna_c';
    dna_rxn = '0.009898 dgtp_n +0.009442 dctp_n + 0.013183 datp_n + 0.013091 dttp_n -> dna_c';

    model = addReaction(model,'protein_rxn', protein_rxn);
    model = addReaction(model,'lipid_rxn', lipid_rxn);
    model = addReaction(model,'rna_rxn', rna_rxn);
    model = addReaction(model,'dna_rxn', dna_rxn);

    if add_thermo
    	model = TFAprepconv(model,thermoData_Recon3);
    else
        model = convFBA2MILP(model,thermoData_Recon3);
        model = addNetFluxVariables(model);
    end
    solveTFAmodelCplex(model,30)
    
end