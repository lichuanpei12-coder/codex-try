function NURBSCtrlplot(NURBS)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSCtrlplot: Plot a NURBS entity along with its control points.
%
% Calling Sequence:
%   NURBSCtrlplot (nurbs)
%
% INPUT:
%   nurbs: NURBS curve, surface or volume, see nrbmak.
%
% Example:
%   Plot the test curve and test surface with their control polygon and
%    control net, respectively
%
% Examples:
%   NURBSCtrlplot(NURBStestCrv)
%   NURBSCtrlplot(NURBStestSurf)
%
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
if (nargin < 1)
    error ('NURBSCtrlplot: Need a NURBS to plot!');
end
% Default values
light='on';
cmap='summer';
colormap (cmap);
hold_flag = ishold;
if (iscell (NURBS.knots))
    if (size (NURBS.knots,2) == 3)
        nsub = 100;
        NURBSplot (NURBS, [nsub nsub nsub], 'light', light, 'colormap', cmap);
        hold on
        % Plot the control points
        coefs = bsxfun (@rdivide, NURBS.coefs(1:3,:,:,:), NURBS.coefs(4,:,:,:));
        coefs = reshape (coefs, 3, []);
        plot3 (coefs(1,:), coefs(2,:), coefs(3,:), 'r.','MarkerSize',20);
        % Plot the control net
        for ii = 1:size (NURBS.coefs, 2)
            for jj = 1:size (NURBS.coefs, 3)
                coefs = reshape (NURBS.coefs(1:3,ii,jj,:), 3, []);
                weights = reshape (NURBS.coefs(4,ii,jj,:), 1, []);
                plot3 (coefs(1,:)./weights, coefs(2,:)./weights, coefs(3,:)./weights,'k--')
            end
            for kk = 1:size (NURBS.coefs, 4)
                coefs = reshape (NURBS.coefs(1:3,ii,:,kk), 3, []);
                weights = reshape (NURBS.coefs(4,ii,:,kk), 1, []);
                plot3 (coefs(1,:)./weights, coefs(2,:)./weights, coefs(3,:)./weights,'k--')
            end
        end
        for jj = 1:size (NURBS.coefs, 3)
            for kk = 1:size (NURBS.coefs, 4)
                coefs = reshape (NURBS.coefs(1:3,:,jj,kk), 3, []);
                weights = reshape (NURBS.coefs(4,:,jj,kk), 1, []);
                plot3 (coefs(1,:)./weights, coefs(2,:)./weights, coefs(3,:)./weights,'k--')
            end
        end
    elseif (size (NURBS.knots,2) == 2) % plot a NURBS surface
        nsub = 100;
        NURBSplot (NURBS, [nsub nsub], 'light', light, 'colormap', cmap);
        hold on
        % And plot the control net
        for ii = 1:size (NURBS.coefs, 2)
            coefs = reshape (NURBS.coefs(1:3,ii,:), 3, []);
            weights = reshape (NURBS.coefs(4,ii,:), 1, []);
            plot3 (coefs(1,:)./weights, coefs(2,:)./weights, coefs(3,:)./weights,'k--')
            plot3 (coefs(1,:)./weights, coefs(2,:)./weights, coefs(3,:)./weights,'r.','MarkerSize',20)
        end
        for jj = 1:size (NURBS.coefs, 3)
            coefs = reshape (NURBS.coefs(1:3,:,jj), 3, []);
            weights = reshape (NURBS.coefs(4,:,jj), 1, []);
            plot3 (coefs(1,:)./weights, coefs(2,:)./weights, coefs(3,:)./weights,'k--')
            plot3 (coefs(1,:)./weights, coefs(2,:)./weights, coefs(3,:)./weights,'r.','MarkerSize',20)
        end
    end
else % plot a NURBS curve
    nsub = 1000;
    NURBSplot (NURBS, nsub);
    hold on
    % And plot the control polygon
    coefs = NURBS.coefs(1:3,:);
    weights = NURBS.coefs(4,:);
    plot3 (coefs(1,:)./weights, coefs(2,:)./weights, coefs(3,:)./weights,'k--')
    plot3 (coefs(1,:)./weights, coefs(2,:)./weights, coefs(3,:)./weights,'r.','MarkerSize',20)
end
if (~hold_flag)
    hold off
end
%-----------------------------------------------------------------------------------------------------------------%
end