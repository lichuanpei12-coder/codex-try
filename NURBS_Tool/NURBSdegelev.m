function inurbs = NURBSdegelev(NURBS, ntimes)
%% Definition of input and output parameters
%=================================================================================================================%
% NRBDEGELEV: Elevate the degree of the NURBS curve, surface or volume.
%
% Calling Sequence:
%   ecrv = NURBSdegelev(crv,utimes);
%   esrf = NURBSdegelev(srf,[utimes,vtimes]);
%   evol = NURBSdegelev(vol,[utimes,vtimes,wtimes]);
%
% INPUT:
%   crv: NURBS curve, see NURBSmak.
%   srf: NURBS surface, see NURBSmak.
%   vol: NURBS volume, see NURBSmak.
%   utimes: Increase the degree along U direction utimes.
%   vtimes: Increase the degree along V direction vtimes.
%   wtimes: Increase the degree along W direction vtimes.
%
% OUTPUT:
%   ecrv: new NURBS structure for a curve with degree elevated.
%   esrf: new NURBS structure for a surface with degree elevated.
%   evol: new NURBS structure for a volume with degree elevated.
%
% Description:
%   Degree elevates the NURBS curve or surface. This function uses the B-Spline function bspdegelev,
%   which interface to an internal 'C' routine.
%
% Example 1: 
%   crv = NURBStestCrv;
%   plot(crv.coefs(1,:),crv.coefs(2,:),'bo')
%   title('Degree elevation along test curve: curve and control polygons.');
%   hold on;
%   plot(crv.coefs(1,:),crv.coefs(2,:),'b--');
%   NURBSplot(crv,48);
%   icrv = NURBSdegelev(crv, 1);
%   plot(icrv.coefs(1,:),icrv.coefs(2,:),'ro')
%   plot(icrv.coefs(1,:),icrv.coefs(2,:),'r--');
%   NURBSplot(icrv,48);
%   hold off;
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if nargin < 2
    error('Input argument must include the NURBS and degree increment.');
end
if ~isstruct(NURBS)
    error('NURBS representation is not structure!');
end
if ~strcmp(NURBS.form,'B-NURBS')
    error('Not a recognised NURBS representation');
end
degree = NURBS.order-1;
if iscell(NURBS.knots)
    if size(NURBS.knots,2) == 3
        % NURBS represents a volume
        [dim,num1,num2,num3] = size(NURBS.coefs);
        % Degree elevate along the w direction
        if ntimes(3) == 0
            coefs = NURBS.coefs;
            knots{3} = NURBS.knots{3};
        else
            coefs = reshape(NURBS.coefs,4*num1*num2,num3);
            [coefs,knots{3}] = bspdegelev(degree(3),coefs,NURBS.knots{3},ntimes(3));
            num3 = size(coefs,2);
            coefs = reshape(coefs,[4 num1 num2 num3]);
        end
        % Degree elevate along the v direction
        if ntimes(2) == 0
            knots{2} = NURBS.knots{2};
        else
            coefs = permute(coefs,[1 2 4 3]);
            coefs = reshape(coefs,4*num1*num3,num2);
            [coefs,knots{2}] = bspdegelev(degree(2),coefs,NURBS.knots{2},ntimes(2));
            num2 = size(coefs,2);
            coefs = reshape(coefs,[4 num1 num3 num2]);
            coefs = permute(coefs,[1 2 4 3]);
        end
        % Degree elevate along the u direction
        if ntimes(1) == 0
            knots{1} = NURBS.knots{1};
        else
            coefs = permute(coefs,[1 3 4 2]);
            coefs = reshape(coefs,4*num2*num3,num1);
            [coefs,knots{1}] = bspdegelev(degree(1),coefs,NURBS.knots{1},ntimes(1));
            coefs = reshape(coefs,[4 num2 num3 size(coefs,2)]);
            coefs = permute(coefs,[1 4 2 3]);
        end
    elseif size(NURBS.knots,2) == 2
        % NURBS represents a surface
        [dim,num1,num2] = size(NURBS.coefs);
        % Degree elevate along the v direction
        if ntimes(2) == 0
            coefs = NURBS.coefs;
            knots{2} = NURBS.knots{2};
        else
            coefs = reshape(NURBS.coefs,4*num1,num2);
            [coefs,knots{2}] = bspdegelev(degree(2),coefs,NURBS.knots{2},ntimes(2));
            num2 = size(coefs,2);
            coefs = reshape(coefs,[4 num1 num2]);
        end
        % Degree elevate along the u direction
        if ntimes(1) == 0
            knots{1} = NURBS.knots{1};
        else
            coefs = permute(coefs,[1 3 2]);
            coefs = reshape(coefs,4*num2,num1);
            [coefs,knots{1}] = bspdegelev(degree(1),coefs,NURBS.knots{1},ntimes(1));
            coefs = reshape(coefs,[4 num2 size(coefs,2)]);
            coefs = permute(coefs,[1 3 2]);
        end
    end
else
    % NURBS represents a curve
    if isempty(ntimes)
        coefs = NURBS.coefs;
        knots = NURBS.knots;
    else
        [coefs,knots] = bspdegelev(degree,NURBS.coefs,NURBS.knots,ntimes);
    end
    
end
% construct new NURBS
inurbs = NURBSmak(coefs,knots);
%-----------------------------------------------------------------------------------------------------------------%
end