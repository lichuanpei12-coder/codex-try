function [csi, zeta] = kntuniform (num, degree, regularity)
%% Definition of input and output parameters
%=================================================================================================================%
% kntuniform: generate uniform open knot vectors in the reference domain.
%
%   [csi, zeta] = kntuniform (num, degree, regularity)
%
% INPUT:
%     num:        number of breaks (in each direction)
%     degree:     polynomial degree (in each direction)
%     regularity: global regularity (in each direction)
%
% OUTPUT:
%     csi:  knots
%     zeta: breaks = knots without repetitions
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (numel(num)~=numel(degree) || numel(num)~=numel(regularity))
    error('kntuniform: num, degree and regularity must have the same length')
else
    for idim=1:numel(num)
        zeta{idim} = linspace (0, 1, num(idim));
        rep  = degree(idim) - regularity(idim);
        if (rep > 0)
            csi{idim}  = [zeros(1, degree(idim)+1-rep)...
                reshape(repmat(zeta{idim}, rep, 1), 1, []) ones(1, degree(idim)+1-rep)];
        else
            error ('kntuniform: regularity requested is too high')
        end
    end
    if (numel(num) == 1)
        csi = csi{1};
        zeta = zeta{1};
    end
end
end
