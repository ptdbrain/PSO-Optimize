function [gbestval, gbest, curve_val, curve_fes] = alg_ATPSODE(fhd, func_num, D, MaxFEs, lb, ub, opts)
% ALG_ATPSODE  PSO thich nghi hoc tu nhom top-p%, co buoc DE tren tap pbest khi
% bay tri tre (Adaptive Top-p PSO with DE - thuat toan de xuat).
%
% Moi the he:
%   1. PSO (c1 = c2 = 2), voi 3 cai tien:
%      a. Hoc xa hoi tu top-p%: diem hoc xa hoi cua moi hat la pbest ngau
%         nhien trong nhom p% tot nhat; p giam tuyen tinh tu 50% ve 1 hat.
%      b. Vmax thich nghi: Vmax_d = 2 * do lech chuan cua tap pbest theo chieu
%         d (chan tren 0.2 * (ub - lb)). Bay phan tan -> buoc dai, bay tu lai
%         -> buoc ngan.
%      c. w theo ty le thanh cong (Nickabadi et al., 2011):
%         w = 0.2 + 0.7 * Ps, Ps = ty le hat cai thien pbest o the he truoc.
%         Khi bay bat dau co cum (Ps tang), w tang de keo dai buoc.
%   2. DE tren tap pbest khi gbest khong cai thien sau G = 5 the he:
%      DE/current-to-pbest/1/bin, F = 0.5, CR = 0.9. Nghiem thu tot hon thay pbest.
%
% opts (tuy chon): dat false de tat tung cai tien; khi tat dung cau hinh PSO chuan
%   opts.topp  = false  hoc tu gbest
%   opts.vmaxa = false  Vmax co dinh 0.2 * (ub - lb)
%   opts.wsr   = false  w giam tuyen tinh 0.9 -> 0.2
%   opts.de    = false  bo buoc DE
%   opts.deadapt = true F, CR thich nghi theo bo nho thanh cong nhu SHADE
%                       (Tanabe & Fukunaga, 2013) thay cho F, CR co dinh

    use = struct('topp', true, 'vmaxa', true, 'wsr', true, 'de', true, 'deadapt', false);
    if nargin >= 7
        f = fieldnames(opts);
        for k = 1:numel(f), use.(f{k}) = opts.(f{k}); end
    end

    NP = 40;                        % Kich thuoc bay
    c = 2.0;                        % He so gia toc c1 = c2
    w_min = 0.2; w_max = 0.9;
    p_max = 0.5;                    % Ty le top-p% luc dau
    v_fac = 2;                      % Vmax = v_fac * do lech chuan cua pbest
    G = 5;                          % So the he gbest dung yen truoc khi chay DE
    p_de = 0.1;                     % Ty le pbest tot nhat cho DE/current-to-pbest
    F0 = 0.5; CR0 = 0.9;            % Tham so DE co dinh
    H = 6;                          % Kich thuoc bo nho M_F, M_CR (khi deadapt)

    lb = repmat(lb, 1, D / numel(lb));
    ub = repmat(ub, 1, D / numel(ub));
    LB = repmat(lb, NP, 1);
    UB = repmat(ub, NP, 1);
    Vmax = repmat(0.2 * (ub - lb), NP, 1);

    % Khoi tao
    pos = LB + (UB - LB) .* rand(NP, D);
    vel = -Vmax + 2 * Vmax .* rand(NP, D);
    [fit, FEs] = eval_pop(fhd, pos, func_num, 0, MaxFEs);
    pbest = pos;
    pbestval = fit;
    [gbestval, gid] = min(pbestval);
    gbest = pbest(gid, :);

    Ps = 0.5;
    stag = 0;                       % So the he gbest khong cai thien
    M_F = 0.5 * ones(H, 1); M_CR = 0.5 * ones(H, 1); mem_pos = 1;

    curve_val = zeros(1, MaxFEs);
    curve_fes = zeros(1, MaxFEs);
    gen = 1;
    curve_val(gen) = gbestval;
    curve_fes(gen) = FEs;

    while FEs < MaxFEs
        gen = gen + 1;
        t = FEs / MaxFEs;

        % --- 1. PSO ---
        if use.wsr
            w = w_min + (w_max - w_min) * Ps;
        else
            w = w_max - (w_max - w_min) * t;
        end
        if use.topp
            [~, sorted] = sort(pbestval);
            k = max(1, round((p_max * (1 - t) + t / NP) * NP));
            social = pbest(sorted(randi(k, NP, 1)), :);
        else
            social = repmat(gbest, NP, 1);
        end
        if use.vmaxa
            Vmax = repmat(min(max(v_fac * std(pbest, 0, 1), 1e-8 * (ub - lb)), 0.2 * (ub - lb)), NP, 1);
        end
        vel = w * vel ...
            + c * rand(NP, D) .* (pbest - pos) ...
            + c * rand(NP, D) .* (social - pos);
        vel = max(-Vmax, min(Vmax, vel));
        pos = max(LB, min(UB, pos + vel));
        [fit, FEs] = eval_pop(fhd, pos, func_num, FEs, MaxFEs);

        improved = fit < pbestval;
        Ps = mean(improved);
        pbest(improved, :) = pos(improved, :);
        pbestval(improved) = fit(improved);

        % --- 2. DE tren tap pbest khi gbest dung yen G the he ---
        if use.de && stag >= G && FEs < MaxFEs
            [~, sorted] = sort(pbestval);
            pb = sorted(randi(max(2, round(p_de * NP)), NP, 1));
            r1 = zeros(NP, 1); r2 = zeros(NP, 1);
            for i = 1:NP
                r1(i) = randi(NP);
                while r1(i) == i, r1(i) = randi(NP); end
                r2(i) = randi(NP);
                while r2(i) == i || r2(i) == r1(i), r2(i) = randi(NP); end
            end

            if use.deadapt
                % F_i (Cauchy), CR_i (Gauss) tu mot o nho ngau nhien
                ri = randi(H, NP, 1);
                CR = min(max(M_CR(ri) + 0.1 * randn(NP, 1), 0), 1);
                CR(M_CR(ri) == -1) = 0;
                F = M_F(ri) + 0.1 * tan(pi * (rand(NP, 1) - 0.5));
                bad = F <= 0;
                while any(bad)
                    F(bad) = M_F(ri(bad)) + 0.1 * tan(pi * (rand(sum(bad), 1) - 0.5));
                    bad = F <= 0;
                end
                F = min(F, 1);
            else
                F = F0 * ones(NP, 1);
                CR = CR0 * ones(NP, 1);
            end

            V = pbest + F .* (pbest(pb, :) - pbest) + F .* (pbest(r1, :) - pbest(r2, :));
            mask = rand(NP, D) < CR;
            mask(sub2ind([NP, D], (1:NP)', randi(D, NP, 1))) = true;
            U = pbest;
            U(mask) = V(mask);
            U = repair_bounds(U, pbest, LB, UB);
            [fu, FEs] = eval_pop(fhd, U, func_num, FEs, MaxFEs);

            better = fu < pbestval;
            if any(better)
                if use.deadapt
                    % Trung binh Lehmer co trong so |delta f|
                    dif = pbestval(better) - fu(better);
                    wk = dif / sum(dif);
                    S_F = F(better); S_CR = CR(better);
                    M_F(mem_pos) = sum(wk .* S_F .^ 2) / sum(wk .* S_F);
                    if sum(wk .* S_CR) == 0
                        M_CR(mem_pos) = -1;
                    else
                        M_CR(mem_pos) = sum(wk .* S_CR .^ 2) / sum(wk .* S_CR);
                    end
                    mem_pos = mod(mem_pos, H) + 1;
                end
                pbest(better, :) = U(better, :);
                pbestval(better) = fu(better);
            end
            stag = -1;              % Dem lai tu dau sau moi lan chay DE
        end

        [val, id] = min(pbestval);
        if val < gbestval
            gbestval = val;
            gbest = pbest(id, :);
            stag = 0;
        else
            stag = stag + 1;
        end
        curve_val(gen) = gbestval;
        curve_fes(gen) = FEs;
    end

    curve_val = curve_val(1:gen);
    curve_fes = curve_fes(1:gen);
end
