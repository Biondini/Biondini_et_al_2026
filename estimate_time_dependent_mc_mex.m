 function Mc_time = estimate_time_dependent_mc_mex(catalog, G, H)
    Mc = estimate_mc_mex(catalog.Time, catalog.Magnitude, G, H);
    Mc_time = table(catalog.Time, Mc, 'VariableNames',{'Time','Mc'});
end
