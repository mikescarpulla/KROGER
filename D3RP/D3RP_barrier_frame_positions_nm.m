function positions = D3RP_barrier_frame_positions_nm(barrier, x)
% Node positions from the barrier's contact (nm), in frame order, a row.
% pyKROGER: pykroger.d3rp.barrier.frame_positions_nm
x = reshape(x, 1, []);
if strcmp(barrier.side, 'left')
    positions = (x - x(1))*1e7;
else
    positions = (x(end) - fliplr(x))*1e7;
end
end
