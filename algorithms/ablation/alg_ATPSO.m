function [bestval, bestx, curve_val, curve_fes] = alg_ATPSO(fhd, func_num, D, MaxFEs, lb, ub)
% ALG_ATPSO  Bien the chi co 3 cai tien PSO (top-p%, Vmax thich nghi, w theo
% ty le thanh cong), bo buoc DE.
    [bestval, bestx, curve_val, curve_fes] = alg_ATPSODE(fhd, func_num, D, MaxFEs, lb, ub, ...
        struct('de', false));
end
