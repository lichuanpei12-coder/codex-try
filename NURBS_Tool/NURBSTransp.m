function tsrf = NURBSTransp(srf)
%% Definition of input and output parameters
%=================================================================================================================%
% NRBTRANSP: Transpose a NURBS surface, by swapping U and V directions.
%
% Calling Sequence:
%   tsrf = nrbtransp(srf)
%
% INPUT:
%   srf: NURBS surface, see nrbmak.
%
% OUTPUT:
%   tsrf: NURBS surface with U and V diretions transposed.
%
% Description:
%
%   Utility function that transposes a NURBS surface, by swapping U and
%   V directions. NURBS curves cannot be transposed.
%
% Example 1:
%    srf = NURBS4surf([0 0 0], [1 0 1], [0 1 1], [1 1 2]);
%    NURBSplot(srf,[20 5]);
%    title('Plane surface and its transposed (translated)')
%    hold on
%    srf.coefs(3,:,:) = srf.coefs(3,:,:) + 10;
%    srf = NURBSTransp(srf);
%    NURBSplot(srf,[20 5]);
%    hold off
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if ~iscell(srf.knots)
    error(' A NURBS curve cannot be transposed.');
elseif size(srf.knots,2) == 3
    error('The transposition of NURBS volumes has not been implemented.');
end
tsrf = NURBSmak(permute(srf.coefs,[1 3 2]), fliplr(srf.knots));
%-----------------------------------------------------------------------------------------------------------------%
end