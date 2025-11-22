%Problem


x1= [-1.5 , 1.5 ,1.5,-1.5];
y1= [1 ,1 ,2,2];
x2= [-0.5 , 0.5 , 0.5, -0.5];
y2 = [0, 0, 1, 1];
plot([x1, x1(1)], [y1, y1(1)], 'k-', 'LineWidth', 2);
hold on;
% Plot the second rectangle (square)
plot([x2, x2(1)], [y2, y2(1)], 'k-', 'LineWidth', 2);
x1=x1';y1=y1';x2=x2';y2=y2';
m1=length(x1);m2=length(x2);
n1=length(y1);n2=length(y2);

N1=m1*n1; % Number of nodes in first rectangle
N2=m2*n2; % Number of nodes in second rectangle
Nodes1=zeros(N1,2);
Nodes2=zeros(N2,2);

I1=(1:n1)';
for i=1:m1
    Nodes1(I1,1)=x1(i);
    Nodes1(I1,2)=y1;
    I1=I1+n1;
end
% Generate nodes of the second rectangle
I2=(1:n2)';
for i=1:m2
    Nodes2(I2,1)=x2(i);
    Nodes2(I2,2)=y2;
    I2=I2+n2;
end
Nodes=[Nodes1;Nodes2];
Nodes=unique(Nodes,'rows');
