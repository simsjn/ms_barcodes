
calibration_dict = {
    'S75' : {
        'column_vol' : 24,
        'dead_vol' : 8.446281433105469,
        'Kav' : [0.09539479, 0.13600265, 0.24925012, 0.37546372, 0.53617663],
        'log10mw' : [4.87506126, 4.63346846, 4.462398, 4.13672057, 3.81291336], #Conalbumin, Ovalbumin, Carbonic anhydrase, Ribonuclease A, Aprotinin
        'stokes_radius' : [3.64, 2.8, 2.01, 1.75, 1.35], #https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8410290/
        'offset_slope': -0.42894168892865114,
        'offset_intercept': - 2.158986129097113,
        'plt_x_range_MW': [3.7, 5],
        'plt_x_range_radius': [1, 4]},
    
    
    'S200' : {
        'column_vol' : 24,
        'dead_vol' : 9.202339172363281,
        'Kav' : [0.029578196619690945, 0.12657503299444656, 0.2799186439877326, 0.3691346554383894, 0.4130282698508954],
        'log10mw' : [5.825426117767823, 5.643452676486188, 5.198657086954422, 4.8750612633917, 4.633468455579586], #Thyroglobulin, Ferritin, Aldolase, Conalbumin, Ovalbumin
        'stokes_radius' : [8.6, 6.1, 4.8, 3.64, 2.8], #https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8410290/
        'offset_slope': -0.3199755879087349,
        'offset_intercept': - 1.9187873556892545,
        'plt_x_range_MW': [4, 6.5],
        'plt_x_range_radius': [0.5, 9]}
}