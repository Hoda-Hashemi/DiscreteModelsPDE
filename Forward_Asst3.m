%Discretization domain
L=1;
Tf=5;
L0=0;
t0=0;
%constants and parameters
alpha =1;
beta =2;
epsilon=0;
%0,1/4,1/2
H=1/8;
%1/8,1/16,1/32;

tau = 0.1*h^2;
%number of nodes
nx = (L-L0)/h +1;
nx=floor(nx);
nt = (Tf-t0)/tau +1;
nt=floor(nt);
% Values of x and t
x=L0:h:L;
t=t0:tau:Tf;
%T:
T=zeros(1,nx);
T(1)=1;
T(nx)=1;
%define IUNK,IUK
IUNK = find(T==0);
UNK = find(T==1);

U= zeros(1,nx);

U(1) = alpha;
U(nx)= beta;

%evalute the elements
v= eps.*(x.^2 + (1 - x).^2) /2;
%Forward:
d = (-2/h^2*ones(1,nx));
l=((- v /2*h)-(1/h^2));
l = l(2:nx);

c= ((v /2*h) -(1/h^2));
c = c(1:nx-1);

%Getting the matrix Euler forward
[I,J,AGIJ] = TableofCoeff(d,l,c);

EF = sparse(I, J, AGIJ);

%solution matrix filling the BC, first row
M=zeros(nt,nx);
u_initial   = alpha +(beta-alpha).* x +sin(2* pi.*x);

M(:,1)=1;
M(:,nx)=2;
M(1,:)=u_initial;

U(UNK) = u_initial(UNK);
U(IUNK)= u_initial(IUNK);

B=eye(length(IUNK),length(IUNK))-tau *EF(IUNK,IUNK);

for t_index= 1:length(t)-1 %excluding t=0 where it is the boundary condition
   
    ux  = beta-alpha +2*pi* exp(-t(t_index)) .*cos(2*pi.*x) ;
    uxx = -4*pi^2*exp(-t(t_index)) .*sin(2*pi.*x);
    ut  = -exp(-t(t_index)) .*sin(2*pi.*x);
    f=ut - uxx + v .* ux;

    M(t_index+1,IUNK) =  M(t_index,IUNK)*B - tau .* (EF(IUNK,UNK)* U(UNK).').' + tau.*f(IUNK);
end





