%% Triangulate
function X = prep12(y1,y2,C1,C2)

    A = [y1(1)*C1(3,:)- C1(1,:);
         y1(2)*C1(3,:)- C1(2,:);
         y2(1)*C2(3,:)- C2(1,:);
         y2(2)*C2(3,:)- C2(2,:) ];

    [U, S, Vt] = svd(A);

    X = Vt(:, end);
    X = X / X(4);
end