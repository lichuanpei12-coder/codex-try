function knots = kntbrkdegmult (breaks, degree, mult)
%% Definition of input and output parameters
%=================================================================================================================%
% kntbrkdegmult: Construct an open knot vector by giving the sequence of
%                knots, the degree and the multiplicity.
%
%   knots = kntbrkdegmult (breaks, degree)
%   knots = kntbrkdegmult (breaks, degree, mult)
%
% INPUT:
%
%     breaks:  sequence of knots.
%     degree:  polynomial degree of the splines associated to the knot vector.
%     mult:    multiplicity of the knots.
%
% OUTPUT:
%
%     knots:  knot vector.
%
% If MULT has as many entries as BREAKS, or as the number of interior
%   knots, a different multiplicity will be assigned to each knot. If
%   MULT is not present, it will be taken equal to 1.
%
% % demo
% breaks = [0 1 2 3 4];
% degree = 3;
% knots = kntbrkdegmult (breaks, degree);
% assert (knots, [0 0 0 0 1 2 3 4 4 4 4])
% 
% % demo
% breaks = [0 1 2 3 4];
% degree = 3;
% reg    = 1;
% knots = kntbrkdegmult (breaks, degree, reg);
% assert (knots, [0 0 0 0 1 1 2 2 3 3 4 4 4 4])
% 
% % demo
% breaks = [0 1 2 3 4];
% degree = 3;
% reg    = [0 1 2];
% knots = kntbrkdegmult (breaks, degree, reg);
% assert (knots, [0 0 0 0 1 1 1 2 2 3 4 4 4 4])
% 
% % demo
% breaks = {[0 1 2 3 4] [0 1 2 3]};
% degree = [3 2];
% reg    = {[0 1 2] 0};
% knots = kntbrkdegmult (breaks, degree, reg);
% assert (knots, {[0 0 0 0 1 1 1 2 2 3 4 4 4 4] [0 0 0 1 1 2 2 3 3 3]})
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (iscell (breaks))
    if (nargin == 2)
        mult = 1;
    end
    if (numel(breaks)~=numel(degree) || numel(breaks)~=numel(mult))
        error('kntbrkdegmult: degree and multiplicity must have the same length as the number of knot vectors')
    end
    degree = num2cell (degree);
    if (~iscell (mult))
        mult = num2cell (mult);
    end
    knots = cellfun (@do_kntbrkdegmult, breaks, degree, mult, 'uniformoutput', false);
else
    if (nargin == 2)
        mult = 1;
    end
    knots = do_kntbrkdegmult (breaks, degree, mult);
end
end
function knots = do_kntbrkdegmult (breaks, degree, mult)
if (numel (breaks) < 2)
    error ('kntbrkdegmult: the knots sequence should contain at least two points')
end
if (numel (mult) == 1)
    mults = [degree+1, mult(ones (1, numel (breaks) - 2)), degree+1];
elseif (numel (mult) == numel (breaks))
    mults = [degree+1 mult(2:end-1) degree+1];
elseif (numel (mult) == numel (breaks) - 2)
    mults = [degree+1 mult degree+1];
else
    error('kntbrkdegmult: the length of mult should be equal to one or the number of knots')
end
if (any (mults > degree+1))
    warning ('kntbrkdegmult: some knots have higher multiplicity than the degree+1')
end
breaks = sort (breaks);
lm = numel (mults);
sm = sum (mults);
mm = zeros (1,sm);
mm (cumsum ([1 reshape(mults (1:end-1), 1, lm-1)])) = ones (1,lm);
knots = breaks (cumsum (mm));
end