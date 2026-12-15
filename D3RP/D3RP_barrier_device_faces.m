function device = D3RP_barrier_device_faces(barrier, frameValues, numFaces)
% Values at the frame faces 1, 2, ... (frame face 1 next to the contact)
% placed at their device faces (a row of numFaces, 0 where the frame does not
% reach).
% pyKROGER: pykroger.d3rp.barrier.device_faces
values = reshape(frameValues, 1, []);
device = zeros(1, numFaces);
count = numel(values);
if strcmp(barrier.side, 'left')
    device(1:count) = values;
else
    device(numFaces - count + 1:numFaces) = fliplr(values);
end
end
