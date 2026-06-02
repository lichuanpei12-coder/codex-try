function pts = aveknt (varargin)
%% Definition of input and output parameters
%=================================================================================================================%
% aveknt:  compute the knot averages (Greville points) of a knot vector
%
% Calling Sequence:
%   pts = aveknt (knt, p)
%   pts = aveknt (nrb)
%
%    INPUT:
%      knt - knot sequence
%      p   - spline order (degree + 1)
%      nrb - NURBS structure (see nrbmak)
%
%    OUTPUT:
%      pts - average knots. If the input is a NURBS, it gives a cell-array,
%        with the average knots in each direction
%
% % demo
% knt = [0 0 0 0.5 1 1 1];
% pts = aveknt (knt, 3);
% assert (pts - [0 1/4 3/4 1] < 1e-14)
% % demo
% knt = {[0 0 0 0.5 1 1 1] [0 0 0 0 1/3 2/3 1 1 1 1]};
% pts = aveknt (knt, [3 4]);
% assert (pts{1} - [0 1/4 3/4 1] < 1e-14);
% assert (pts{2} - [0 1/9 1/3 2/3 8/9 1] < 1e-14);
% % demo
% nrb = nrb4surf([0 0], [1 0], [0 1], [1 1]);
% nrb = nrbkntins (nrbdegelev (nrb, [1 2]), {[1/2] [1/3 2/3]});
% pts = aveknt (nrb);
% assert (pts{1} - [0 1/4 3/4 1] < 1e-14);
% assert (pts{2} - [0 1/9 1/3 2/3 8/9 1] < 1e-14);
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (nargin == 1)
    if (isfield (varargin{1}, 'form'))
        nrb = varargin{1};
        knt = nrb.knots;
        order = nrb.order;
    else
        error ('The input should be a NURBS structure, or a knot vector and the order. See the help for details')
    end
elseif (nargin == 2)
    knt = varargin{1};
    order = varargin{2};
else
    error ('The input should be a NURBS structure, or a knot vector and the order. See the help for details')
end
onedim = false;
if (~iscell (knt))
    knt = {knt};
    onedim = true;
end
ndim = numel (knt);
pts = cell (ndim, 1);
for idim = 1:ndim
    if (numel (knt{idim}) < order(idim)+1)
        error ('The knot vector must contain at least p+2 knots, with p the degree')
    end
    knt_aux = repmat (knt{idim}(2:end-1), 1, order(idim)-1);
    knt_aux = [knt_aux(:); zeros(order(idim)-1, 1)];
    knt_aux = reshape (knt_aux, [], order(idim)-1);
    pts{idim} = sum (knt_aux.', 1) / (order(idim)-1);
    pts{idim} = pts{idim}(1:end-order(idim)+1);
end
if (onedim)
    pts = pts{1};
end
end