h = 1/3; % horizontal step size
k = 1/3; % vertical step size

titles = ["h";"cond(A)";"max_i |u_ij-U_ij|";"max/h^2";"Elasped time"];
H = [1/10,1/16,1/20];
condA = [];
maxI = [];
maxOverh2 = [];
elapsedTime = [];
tiles = tiledlayout(1,3);
pink = [1,0.7529,0.7961];
colors = ["p", "p", "p"];
ci=1;
for h = H
    tic
    k=h;
    % preparing the mesh and the x and y values
    left =-5;
    right = 5;
    Nx = (abs(left-right)/h + 1);
    Ny = (abs(left-right)/k + 1);
    x = linspace(left,right,Nx);
    y = linspace(left,right,Ny);
    [p,q] = meshgrid(x, y);
    points = [p(:) q(:)];
    x = points(:,1);
    y = points(:,2);
    
    b = x.^2 + y.^2;
    u = (1 + x + y).*sin(x.*y);
    f = -2*(x + y).*cos(x.*y)+2*b.*u;
    
    %check if x or y are at the boundary to set up T, IUK, and IUNK
    T = (x == left|y == left|x == right|y == right);
    IUK = find(T==1);
    IUNK = find(T==0);
    
    fours = (zeros(1, Ny)+4);
    minusOnes = (zeros(1, Ny-1)-1);
    
    %preparing the blocks B and D
    BIJ = [minusOnes, fours, minusOnes]; 
    DIJ = (zeros(1, Ny)-1);
    Ib = [2:Ny, 1:Ny, 1:Ny-1];
    Jb = [1:Ny-1, 1:Ny, 2:Ny];
    B = sparse(Ib,Jb,BIJ);
    D = sparse(1:Ny, 1:Ny, DIJ); 
    
    len = length(u);
    DL = eye(len/Ny);
    RDL = diag(ones(1,len/Ny-1),1);
    LDL = diag(ones(1,len/Ny-1),-1);
    
    AG = kron(DL,B)+kron(RDL,D)+kron(LDL,D); % adding the blocks using kron()
    AG = AG./(h*k); % multiplying by (1/hk)
    AG = AG+sparse(1:length(b),1:length(b),b); %adding b_I to the diagonal
    A = AG(IUNK,IUNK); % extracting A from AG
    
    F = f(IUNK)-AG(IUNK,IUK)*u(IUK);
    
    U = A\F; % solving the matrix equation
    
    V = zeros(length(u),1);
    V(IUNK) = U; % storing the predicted values
    V(IUK) = u(IUK); % storing the boundary values
    
    diff = abs(V - u);

    condA = [condA, condest(A)];
    
    maxI = [maxI, max(diff)];
    maxOverh2 = [maxOverh2, max(diff)/(h^2)];
    t = toc;
    elapsedTime = [elapsedTime, t];
    
    % x_axis = left:h:right;
    % y_axis = left:k:right;
    % reshapedV = reshape(V,length(x_axis),abs(length(y_axis)));
    nexttile;

    scatter3(x,y,V,1,'color',colors(ci));
    ci = ci+1;
    % scatter3(xx,yy,uu,1,'black')

end

Tabel = table(H.',condA.',maxI.',maxOverh2.',elapsedTime.');
polyfit(log(H),log(maxI),1);

surfx = linspace(left,right,500);
surfy = linspace(left,right,500);
[pp,qq] = meshgrid(surfx, surfy);
ppoints = [pp(:) qq(:)];
xx = ppoints(:,1);
yy = ppoints(:,2);
uu = (1 + xx + yy).*sin(xx.*yy);