% Planar diagrams - representing knots in a computer 
% Want in the form [  ;   ;   ;   ;   ;   ] with each section a crossing for the
% knot
% each crossing in form i j k l (so the code makes sense)
knot_test = [1 9 2 8; 3 10 4 11; 5 3 6 2; 7 1 8 12; 9 4 10 5; 11 7 12 6];
w = FindingWrithe(knot_test)


%this finds the knot writhe
function writhe = FindingWrithe(knot)
n = size(knot, 1);      %crossings 
N = 2 * n;              %edge labels (oriented so must visit each crossing twice)
writhe = 0;
for i = 1:n
    j = knot(i,2);
    l = knot(i,4);
    if mod(j - l, N) == 1        %over-strand goes l to j cyclically
        writhe = writhe + 1;
    elseif mod(l - j, N) == 1    %over-strand goes j to l cyclically
        writhe = writhe - 1;
    end
end
end


%this finds the knot KauffmanBracket 
function bracket = KauffmanBracket(knot)
end