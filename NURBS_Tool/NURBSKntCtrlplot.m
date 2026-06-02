function NURBSKntCtrlplot(NURBS)
%% Definition of input and output parameters
%=================================================================================================================%
% NURBSCtrlplot: Plot a NURBS entity along with its control points.
%
% Calling Sequence:
%   NURBSKntCtrlplot (nurbs)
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
        bnd = NURBSExtract (NURBS);
        NURBSKntplot (bnd(1));
        hold on
        for iface = 2:6
            NURBSKntplot(bnd(iface));
        end
        % Plot the control points
        coefs = bsxfun (@rdivide, NURBS.coefs(1:3,:,:,:), NURBS.coefs(4,:,:,:));
        coefs = reshape (coefs, 3, []);
        plot3 (coefs(1,:), coefs(2,:), coefs(3,:), 'r.','MarkerSize',20);
    elseif (size (NURBS.knots,2) == 2) % plot a NURBS surface
        nsub = 100;
        NURBSplot (NURBS, [nsub nsub], 'light', light, 'colormap', cmap);
        hold on
        % And plot the knots
        knt1 = unique (NURBS.knots{1}(NURBS.order(1):end-NURBS.order(1)+1));
        knt2 = unique (NURBS.knots{2}(NURBS.order(2):end-NURBS.order(2)+1));
        p1 = NURBSEval (NURBS, {knt1, linspace(knt2(1),knt2(end),nsub)});
        p2 = NURBSEval (NURBS, {linspace(knt1(1),knt1(end),nsub), knt2});
        if (any (NURBS.coefs(3,:)))
            % surface in a 3D space
            for ii = 1:numel(knt1)
                plot3(squeeze(p1(1,ii,:)), squeeze(p1(2,ii,:)),squeeze(p1(3,ii,:)),'k');
            end
            for ii = 1:numel(knt2)
                plot3(squeeze(p2(1,:,ii)), squeeze(p2(2,:,ii)),squeeze(p2(3,:,ii)),'k');
            end
        else
            % plain surface
            for ii = 1:numel(knt1)
                plot (squeeze(p1(1,ii,:)), squeeze (p1(2,ii,:)),'k');
            end
            for ii = 1:numel(knt2)
                plot (p2(1,:,ii),p2(2,:,ii),'k');
            end
        end
        % And plot the control net
        for ii = 1:size (NURBS.coefs, 2)
            coefs = reshape (NURBS.coefs(1:3,ii,:), 3, []);
            weights = reshape (NURBS.coefs(4,ii,:), 1, []);
            plot3(coefs(1,:)./weights, coefs(2,:)./weights, coefs(3,:)./weights, 'r.','MarkerSize',20)
        end
        for jj = 1:size (NURBS.coefs, 3)
            coefs = reshape (NURBS.coefs(1:3,:,jj), 3, []);
            weights = reshape (NURBS.coefs(4,:,jj), 1, []);
            plot3(coefs(1,:)./weights, coefs(2,:)./weights, coefs(3,:)./weights, 'r.','MarkerSize',20)
        end
    end
else % plot a NURBS curve
    nsub = 1000;
    NURBSplot(NURBS, nsub);
    hold on
    % And plot the knots
    order = NURBS.order;
    p = NURBSEval (NURBS, unique (NURBS.knots(order:end-order+1)));
    if (any (NURBS.coefs(3,:))) % plot a 3D curve
        plot3 (p(1,:), p(2,:), p(3,:),'rs','MarkerSize',8,'MarkerFaceColor','r');
    else % plot a 2D curve
        plot (p(1,:), p(2,:), 'rs','MarkerSize',8,'MarkerFaceColor','r');
    end
    % And plot the control polygon
    coefs = NURBS.coefs(1:3,:);
    weights = NURBS.coefs(4,:);
    plot3(coefs(1,:)./weights, coefs(2,:)./weights, coefs(3,:)./weights,'r.','MarkerSize',20)
end
if (~hold_flag)
    hold off
end
%-----------------------------------------------------------------------------------------------------------------%
end