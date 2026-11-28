% compute estrogen inhibition / activation factors on RAS

function [est,est_RAS] = estrogen (age)

    % definite estrogen parameters for each RAS component
    eRen = 0.3;
    eAGT = 0.2;
    eACE = 3.5;
    eAT1R = 0.5;
    eAT2R = 0.1;

    % compute estrogen level, given age
    est = get_estrogen (age);

    est_RAS.Ren = get_g(est, eRen, -1);
    est_RAS.AGT = get_g(est, eAGT, 1);
    est_RAS.ACE = get_g(est, eACE, -1);
    est_RAS.AT1R = get_g(est, eAT1R, -1);
    est_RAS.AT2R = get_g(est, eAT2R, 1);

end

function est = get_estrogen (age)

    % age is in years

    age_old = 50;  % yep, estrogen decline starts at 50, sobs
    tau_e   = 2.6; % slope of decline, fitted parameter
    alpha   = 1.0;

    est = ones(1,length(age));  % baseline estrogen
    ii = find(age >= age_old); 
    est(ii) = alpha ./ (1 + (age(ii)-age_old)/tau_e);

end  % end function est

function g = get_g (est, e_i, dir)

% est: estorgen level, e_i: mechanism specific parameter, dir: plus or
% minus

    e_ratio = est/e_i;

    if dir > 0  % computing g_plus
        Vmax = e_i + 1;
        g    = Vmax * (e_ratio) ./ (1+e_ratio);
    else  % computing g_minus
        Vmax = (e_i + 1)/e_i;
        g    = Vmax ./ (1+e_ratio);
    end
end  % function g


