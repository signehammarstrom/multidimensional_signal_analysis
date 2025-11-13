%% Triangulate
function X = prep12(y1,y2,C1,C2)
    

    y1c = liu_crossop(y1);
    y2c = liu_crossop(y2);
    A = [y1c*C1 ; y2c*C2];
    A = A([1 2 4 5], :);
    [~,~, V] = svd(A);
    X = V(:, end);
    X = X/X(4);
end