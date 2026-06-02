%% illustration of the first example in the reference "Isogeometric analysis: An overview and computer implementation aspects"
knots{1} = [0 0 0 0.5 1 1 1];
knots{2} = knots{1};
coefs(:,:,1) = [0 1 2 3; 0 0 0 0];
coefs(:,:,2) = [0 1 2 3; 1 1 1 1];
coefs(:,:,3) = [0 1 2 3; 2 2 2 2];
coefs(:,:,4) = [0 1 2 3; 3 3 3 3];
NURBS = NURBSmak(coefs, knots);
NURBSplot(NURBS,[100 100],'light','on')
NURBSKntplot(NURBS)
figure
NURBSCtrlplot(NURBS)
% plot the basis functions in each direction
nurbs = NURBSmak(coefs(:,:,1), knots{1});
u = linspace(0, 1, 3000);
[B, id] = NURBSBasisFunc (u, nurbs);
id1 = zeros(size(u,nurbs.number));
B1 = zeros(size(u,nurbs.number));
u = linspace(0, 5, 3000);
xplot1 = cell(nurbs.number,1);
for i = 1:nurbs.number
    for j = 1:size(id,2)
        id1(find(id(:,j) == i),i) = i;
        B1(find(id(:,j) == i),i) = B(find(id(:,j) == i),j);
    end
    xplot1{i} = find(id1(:,i)~=0);
end
figure
for i = 1:nurbs.number
    plot(u(xplot1{i}),B1(xplot1{i},i))
    hold on
end
% the control points in each element
node_pattern = (reshape(1:1:prod(NURBS.number),NURBS.number(2),NURBS.number(1)))';
% NURBS.number(2) is the number of control points in y-direction, which also corresponds to the number of x-directional nodes.
% the node_pattern corresponds to the global number of the basis functions. the row direction corresponds to the first 
% parametric direction, and the column direction corresponds to the second parametric direction. however,the number in matrix
% for the MATLAB is ordered by the way: first the column then the row.
Num_Ele = NURBS.number-NURBS.order+1;
Conn_u = zeros(Num_Ele(1),NURBS.order(1)); % each direction of the element has the number ('order') of control points or non-zero basis functions.
Conn_v = zeros(Num_Ele(2),NURBS.order(2));
% the local number of the control ponts or non-zero basis functions in the first parametric direction for the elements
for i = 1:Num_Ele(1)
    Conn_u(i,:) = i:1:i+NURBS.order(1)-1;
end
% the local number of the control ponts or non-zero basis functions in the second parametric direction for the elements
for i = 1:Num_Ele(2)
    Conn_v(i,:) = i:1:i+NURBS.order(2)-1;
end
Conn_Ele = zeros(prod(Num_Ele),prod(NURBS.order));
for i = 1:size(Conn_v,1)
    for j = 1:size(Conn_u,1)
        n = (i-1)*size(Conn_u,1) + j;
        Conn_Ele(n,:) = reshape(node_pattern(Conn_v(i,:), Conn_u(j,:))',1,prod(NURBS.order));
    end
end
[INC, IEN, ~, ~] = Connect_array2D(NURBS.number(1), NURBS.number(2), NURBS.order(1)-1, NURBS.order(2)-1, numel(NURBS.order))