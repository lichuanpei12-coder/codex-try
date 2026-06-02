function srf = NURBSsquare(corner, lengthx, lengthy, varargin)
%% Definition of input and output parameters
%=================================================================================================================%
% NRBSQUARE: create the NURBS surface for a square.
%
% Calling Sequence:
%
% srf = nrbsquare (corner, lengthx, lengthy);
% srf = nrbsquare (corner, lengthx, lengthy, degree);
% srf = nrbsquare (corner, lengthx, lengthy, degree, nsub);
%
% INPUT:
%   corner  : the coordinates of the bottom left corner of the square.
%   lenghtx : the length along the x direction.
%   lenghty : the length along the y direction.
%   degree  : the degree of the NURBS surface, in each direction.
%   nsub    : the number of subdivision of the NURBS surface, in each direction.
%
% OUTPUT:
%   srf     : the NURBS surface.
%
% Demo
% srf = NURBSsquare ([], 1, 2, 2, 4);
% assert (srf.order, [3 3]);
% knt = [0 0 0 1/4 1/2 3/4 1 1 1];
% assert (srf.knots, {knt knt})
% x = linspace (0, 1, 100);
% [X,Y] = ndgrid (x, x);
% vals = NURBSEval (srf, {x x});
% assert (squeeze(vals(1,:,:)), X, 1e-15);
% assert (squeeze(vals(2,:,:)), 2*Y, 1e-15);
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (isempty (corner))
    corner = [0 0];
end
nsub = [1 1];
degree = [1 1];
if (numel (varargin) >= 1)
    if (numel (varargin{1}) == 1)
        degree = [varargin{1} varargin{1}];
    elseif (numel (varargin{1}) == 2)
        degree = varargin{1};
    else
        error ('The degree vector should provide the degree in each direction (two values).');
    end
    if (numel (varargin) == 2)
        if (numel (varargin{2}) == 1)
            nsub = [varargin{2} varargin{2}];
        elseif (numel (varargin{2}) == 2)
            nsub = varargin{2};
        else
            error ('The nsub vector should provide the number of intervals in each direction (two values).');
        end
    end
end
srf = NURBS4surf (corner, corner+[lengthx 0], corner+[0 lengthy], corner+[lengthx lengthy]);
srf = NURBSdegelev (srf, degree-[1 1]);
[~,~,new_knots] = kntrefine (srf.knots, nsub-1, degree, degree-[1 1]);
srf = NURBSkntins (srf, new_knots);
%-----------------------------------------------------------------------------------------------------------------%
end