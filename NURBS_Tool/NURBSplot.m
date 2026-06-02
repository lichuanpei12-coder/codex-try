function NURBSplot(NURBS, NumConPt, varargin)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSplot: Plot a NURBS curve or surface, or the boundary of a NURBS volume.
%
% Calling Sequence:
%   NURBSplot(NURBS, NumConPt)
%   NURBSplot(NURBS, NumConPt, p, v)
%
% INPUT:
%   NURBS    : NURBS curve, surface or volume, see NURBSmak.
%   NumConPt : Number of evaluation points, for a surface or volume, a row vector with the number of points
%        along each direction.
%
%   [p,v]       : property/value options
%               Valid property/value pairs include:
%               Property        Value/{Default}
%               -----------------------------------
%               light           {off} | on
%               colormap        {'copper'}
%
% Example 1:
%
%   Plot the test curve with 100 points along the U direction
%   NURBScrv = NURBStestCrv;
%   NURBSplot(NURBScrv,100)
%   title('Test curve')
%   hold off
%
% Example 2:
%    sphere = NURBSRevolve(nrbcirc(1,[],0.0,pi),[0.0 0.0 0.0],[1.0 0.0 0.0]);
%    NURBSplot(sphere,[40 40],'light','on');
%    title('Ball and tori - surface construction by revolution');
%    hold on;
%    torus = NURBSRevolve(nrbcirc(0.2,[0.9 1.0]),[0.0 0.0 0.0],[1.0 0.0 0.0]);
%    NURBSplot(torus,[40 40],'light','on');
%    NURBSplot(NURBSTransform(torus,vectrans([-1.8])),[20 10],'light','on');
%    hold off;
%
% Example 3:
%    pnts = [3.0 5.5 5.5 1.5 1.5 4.0 4.5;
%            0.0 0.0 0.0 0.0 0.0 0.0 0.0;
%            0.5 1.5 4.5 3.0 7.5 6.0 8.5];
%    crv = NURBSmak(pnts,[0 0 0 1/4 1/2 3/4 3/4 1 1 1]);
%    xx = vecrotz(25*pi/180)*vecroty(15*pi/180)*vecrotx(20*pi/180);
%    nrb = NURBSTransform(crv,vectrans([5 5])*xx);
%    pnt = [5 5 0]';
%    vec = xx*[0 0 1 1]';
%    srf = NURBSRevolve(nrb,pnt,vec(1:3));
%    p = NURBSEval(srf,{linspace(0.0,1.0,100) linspace(0.0,1.0,100)});
%    surfl(squeeze(p(1,:,:)),squeeze(p(2,:,:)),squeeze(p(3,:,:)));
%    title('Construct of a 3D surface by revolution of a curve.');
%    shading interp;
%    colormap(copper);
%    axis equal;
%    hold off
%
% Example 4:
%    knots = {[0 0 0 1/2 1 1 1] [0 0 0 1 1 1]...
%             [0 0 0 1/6 2/6 1/2 1/2 4/6 5/6 1 1 1]};
%    coefs = [-1.0000   -0.9734   -0.7071    1.4290    1.0000    3.4172
%             0    2.4172         0    0.0148   -2.0000   -1.9734
%             0    2.0000    4.9623    9.4508    4.0000    2.0000
%        1.0000    1.0000    0.7071    1.0000    1.0000    1.0000
%       -0.8536         0   -0.6036    1.9571    1.2071    3.5000
%        0.3536    2.5000    0.2500    0.5429   -1.7071   -1.0000
%             0    2.0000    4.4900    8.5444    3.4142    2.0000
%        0.8536    1.0000    0.6036    1.0000    0.8536    1.0000
%       -0.3536   -4.0000   -0.2500   -1.2929    1.7071    1.0000
%        0.8536         0    0.6036   -2.7071   -1.2071   -5.0000
%             0    2.0000    4.4900   10.0711    3.4142    2.0000
%        0.8536    1.0000    0.6036    1.0000    0.8536    1.0000
%             0   -4.0000         0    0.7071    2.0000    5.0000
%        1.0000    4.0000    0.7071   -0.7071   -1.0000   -5.0000
%             0    2.0000    4.9623   14.4142    4.0000    2.0000
%        1.0000    1.0000    0.7071    1.0000    1.0000    1.0000
%       -2.5000   -4.0000   -1.7678    0.7071    1.0000    5.0000
%             0    4.0000         0   -0.7071   -3.5000   -5.0000
%             0    2.0000    6.0418   14.4142    4.0000    2.0000
%        1.0000    1.0000    0.7071    1.0000    1.0000    1.0000
%       -2.4379         0   -1.7238    2.7071    1.9527    5.0000
%       0.9527    4.0000    0.6737    1.2929   -3.4379   -1.0000
%             0    2.0000    6.6827   10.0711    4.0000    2.0000
%        1.0000    1.0000    0.7071    1.0000    1.0000    1.0000
%       -0.9734   -1.0000   -0.6883    0.7071    3.4172    1.0000
%        2.4172         0    1.7092   -1.4142   -1.9734   -2.0000
%             0    4.0000    6.6827    4.9623    4.0000         0
%        1.0000    1.0000    0.7071    0.7071    1.0000    1.0000
%             0   -0.8536         0    0.8536    3.5000    1.2071
%        2.5000    0.3536    1.7678   -1.2071   -1.0000   -1.7071
%             0    3.4142    6.0418    4.4900    4.0000         0
%        1.0000    0.8536    0.7071    0.6036    1.0000    0.8536
%       -4.0000   -0.3536   -2.8284    1.2071    1.0000    1.7071
%             0    0.8536         0   -0.8536   -5.0000   -1.2071
%             0    3.4142    7.1213    4.4900    4.0000         0
%        1.0000    0.8536    0.7071    0.6036    1.0000    0.8536
%       -4.0000         0   -2.8284    1.4142    5.0000    2.0000
%        4.0000    1.0000    2.8284   -0.7071   -5.0000   -1.0000
%             0    4.0000   10.1924    4.9623    4.0000         0
%        1.0000    1.0000    0.7071    0.7071    1.0000    1.0000
%       -4.0000   -2.5000   -2.8284    0.7071    5.0000    1.0000
%        4.0000         0    2.8284   -2.4749   -5.0000   -3.5000
%             0    4.0000   10.1924    6.0418    4.0000         0
%        1.0000    1.0000    0.7071    0.7071    1.0000    1.0000
%             0   -2.4379         0    1.3808    5.0000    1.9527
%        4.0000    0.9527    2.8284   -2.4309   -1.0000   -3.4379
%             0    4.0000    7.1213    6.6827    4.0000         0
%        1.0000    1.0000    0.7071    0.7071    1.0000    1.0000
%       -1.0000   -0.9734    0.2071    2.4163    1.0000    3.4172
%             0    2.4172   -1.2071   -1.3954   -2.0000   -1.9734
%        2.0000    4.0000    7.0178    6.6827    2.0000         0
%        1.0000    1.0000    1.0000    0.7071    1.0000    1.0000
%       -0.8536         0    0.3536    2.4749    1.2071    3.5000
%        0.3536    2.5000   -0.8536   -0.7071   -1.7071   -1.0000
%        1.7071    4.0000    6.3498    6.0418    1.7071         0
%        0.8536    1.0000    0.8536    0.7071    0.8536    1.0000
%       -0.3536   -4.0000    0.8536    0.7071    1.7071    1.0000
%        0.8536         0   -0.3536   -3.5355   -1.2071   -5.0000
%        1.7071    4.0000    6.3498    7.1213    1.7071         0
%        0.8536    1.0000    0.8536    0.7071    0.8536    1.0000
%             0   -4.0000    1.2071    3.5355    2.0000    5.0000
%        1.0000    4.0000   -0.2071   -3.5355   -1.0000   -5.0000
%        2.0000    4.0000    7.0178   10.1924    2.0000         0
%        1.0000    1.0000    1.0000    0.7071    1.0000    1.0000
%       -2.5000   -4.0000   -0.5429    3.5355    1.0000    5.0000
%             0    4.0000   -1.9571   -3.5355   -3.5000   -5.0000
%        2.0000    4.0000    8.5444   10.1924    2.0000         0
%        1.0000    1.0000    1.0000    0.7071    1.0000    1.0000
%       -2.4379         0   -0.0355    3.5355    1.9527    5.0000
%        0.9527    4.0000   -1.4497   -0.7071   -3.4379   -1.0000
%        2.0000    4.0000    9.4508    7.1213    2.0000         0
%        1.0000    1.0000    1.0000    0.7071    1.0000    1.0000];
%    coefs = reshape(coefs, 4, 4, 3, 9);
%    horseshoe = NURBSmak(coefs, knots);
%    NURBSplot(horseshoe, [6, 6, 50], 'light', 'on');
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
nargs = nargin;
if nargs < 2
    error('Need a NURBS to plot and the number of subdivisions!');
elseif rem(nargs+2,2)
    error('Param value pairs expected')
end
% Default values
light='off';
cmap='summer';
% Recover Param/Value pairs from argument list
for i=1:2:nargs-2
    Param = varargin{i};
    Value = varargin{i+1};
    if (~ischar(Param))
        error('Parameter must be a string')
    elseif size(Param,1)~=1
        error('Parameter must be a non-empty single row string.')
    end
    switch lower(Param)
        case 'light'
            light = lower(Value);
            if (~ischar(light))
                error('light must be a string.')
            elseif ~(strcmp(light,'off') | strcmp(light,'on'))
                error('light must be off | on')
            end
        case 'colormap'
            if ischar(Value)
                cmap = lower(Value);
            elseif size(Value, 2) ~= 3
                error('colormap must be a string or have exactly three columns.')
            else
                cmap=Value;
            end
        otherwise
            error('Unknown parameter: %s', Param)
    end
end
colormap(cmap);
% convert the number of subdivisions in number of points
NumConPt = NumConPt+1;
% plot the curve or surface
if (iscell(NURBS.knots))
    if (size(NURBS.knots,2) == 2) % plot a NURBS surface
        knt = NURBS.knots;
        order = NURBS.order;
        p = NURBSEval(NURBS,{linspace(knt{1}(order(1)),knt{1}(end-order(1)+1),NumConPt(1)) ...
            linspace(knt{2}(order(2)),knt{2}(end-order(2)+1),NumConPt(2))});
        if (strcmp(light,'on'))
            % light surface
            surfl(squeeze(p(1,:,:)), squeeze(p(2,:,:)), squeeze(p(3,:,:)));
            shading interp;
        else
            surf(squeeze(p(1,:,:)), squeeze(p(2,:,:)), squeeze(p(3,:,:)));
            shading faceted;
        end
    elseif (size(NURBS.knots,2) == 3) % plot the boundaries of a NURBS volume
        bnd = NURBSExtract(NURBS);
        hold_flag = ishold;
        NURBSplot(bnd(1), NumConPt(2:3), varargin{:});
        hold on
        NURBSplot(bnd(2), NumConPt(2:3), varargin{:});
        NURBSplot(bnd(3), NumConPt([1 3]), varargin{:});
        NURBSplot(bnd(4), NumConPt([1 3]), varargin{:});
        NURBSplot(bnd(5), NumConPt(1:2), varargin{:});
        NURBSplot(bnd(6), NumConPt(1:2), varargin{:});
        if (~hold_flag)
            hold off
        end
    else
        error('NURBSplot: some argument is not correct')
    end
else
    % plot a NURBS curve
    order = NURBS.order;
    p = NURBSEval(NURBS,linspace(NURBS.knots(order), NURBS.knots(end-order+1), NumConPt));
    if (any(NURBS.coefs(3,:))) % 3D curve
        plot3(p(1,:), p(2,:), p(3,:));
        grid on;
    else % 2D curve
        plot(p(1,:), p(2,:));
    end
end
axis equal;
%-----------------------------------------------------------------------------------------------------------------%
end