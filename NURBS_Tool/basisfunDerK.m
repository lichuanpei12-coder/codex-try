function BasisFunK = basisfunDerK(Id_knspan, u, p, knot_U, NumDer)
%% Definition of input and output parameters
%=================================================================================================================%
% solving the derivatives of basis functions at eluvation point u (Algorithm A2.3 from 'The NURBS BOOK' pg72)
% evalute nonzero basis functions and first derivative
% INPUT  :
%     Id_knspan  : current knotspan
%     u          : evaluation point
%     p          : degree of the basis functions
%     knot_U     : knot vector
%     nders      : 
% OUTPUT :
%     ders       : ders(u, nders, i) the (nders-1)-th derivative of i-th basis function at u-th point
% Example:
%   p = 2;
%   u = [2.5 3.5]; 
%   knot_U = [0 0 0 1 2 3 4 4 5 5 5];
%   Id_knspan =  [4 5];
%   B = [ 0.1250    0.7500    0.1250
%         0.1250    0.6250    0.2500 ] numel(u) * (p+1)
%   BasisFunK = basisfunDerK(Id_knspan, u, p, knot_U, 3)
%   BasisFunK(:,:,1) =
% 
%        0.1250   -0.5000    1.0000         0
%        0.1250   -0.5000    1.0000         0
% 
%   BasisFunK(:,:,2) =
% 
%        0.7500         0   -2.0000         0
%        0.6250   -0.5000   -3.0000         0
% 
%   BasisFunK(:,:,3) =
% 
%        0.1250    0.5000    1.0000         0
%        0.2500    1.0000    2.0000         0
%
%  numel(u) * (nders+1) * (p+1): the 0 column denote the 0-order derivative of
%  two evalution points for p+1 basis functions
%=================================================================================================================%
%% main codes
%-----------------------------------------------------------------------------------------------------------------%
BasisFunK = zeros(numel(u),NumDer+1, p+1);
for i = 1:numel(u)
    Id_knspan_i = Id_knspan(i)+1; %% convert to base-1 numbering of knot spans
    u_i = u(i);
    ders = zeros(NumDer+1,p+1);
    ndu = zeros(p+1,p+1);
    left = zeros(p+1);
    right = zeros(p+1);
    a = zeros(2,p+1);
    ndu(1,1) = 1;
    for j = 1:p
        left(j+1) = u_i - knot_U(Id_knspan_i+1-j);
        right(j+1) = knot_U(Id_knspan_i+j) - u_i;
        saved = 0;
        for r = 0:j-1
            ndu(j+1,r+1) = right(r+2) + left(j-r+1);
            temp = ndu(r+1,j)/ndu(j+1,r+1);
            ndu(r+1,j+1) = saved + right(r+2)*temp;
            saved = left(j-r+1)*temp;
        end
        ndu(j+1,j+1) = saved;
    end
    for j = 0:p
        ders(1,j+1) = ndu(j+1,p+1);
    end
    for r = 0:p
        s1 = 0;
        s2 = 1;
        a(1,1) = 1;
        for k = 1:NumDer %compute kth derivative
            d = 0;
            rk = r-k;
            pk = p-k;
            if (r >= k)
                a(s2+1,1) = a(s1+1,1)/ndu(pk+2,rk+1);
                d = a(s2+1,1)*ndu(rk+1,pk+1);
            end
            if (rk >= -1)
                j1 = 1;
            else
                j1 = -rk;
            end
            if ((r-1) <= pk)
                j2 = k-1;
            else
                j2 = p-r;
            end
            for j = j1:j2
                a(s2+1,j+1) = (a(s1+1,j+1) - a(s1+1,j))/ndu(pk+2,rk+j+1);
                d = d + a(s2+1,j+1)*ndu(rk+j+1,pk+1);
            end
            if (r <= pk)
                a(s2+1,k+1) = -a(s1+1,k)/ndu(pk+2,r+1);
                d = d + a(s2+1,k+1)*ndu(r+1,pk+1);
            end
            ders(k+1,r+1) = d;
            j = s1;
            s1 = s2;
            s2 = j;
        end
    end
    r = p;
    for k = 1:NumDer
        for j = 0:p
            ders(k+1,j+1) = ders(k+1,j+1)*r;
        end
        r = r*(p-k);
    end
    BasisFunK(i, :, :) = ders;
end
%-----------------------------------------------------------------------------------------------------------------%
end