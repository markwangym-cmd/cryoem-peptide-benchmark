"""Evaluate large CPU convolutions in spatial slabs, with the original weights."""
from math import prod
import torch
import torch.nn.functional as F
from torch.nn.modules.utils import _triple

native_conv3d = F.conv3d

def conv3d(input, weight, bias=None, stride=1, padding=0, dilation=1, groups=1, *, budget=256 * 1024**2):
    if input.device.type != "cpu" or isinstance(padding, str) or input.ndim != 5:
        return native_conv3d(input, weight, bias, stride, padding, dilation, groups)
    stride, padding, dilation = map(_triple, (stride, padding, dilation))
    kernels = weight.shape[-3:]
    effective = [1 + (k - 1) * d for k, d in zip(kernels, dilation)]
    out_shape = [(v + 2 * p - e) // s + 1 for v, p, e, s in zip(input.shape[-3:], padding, effective, stride)]
    bytes_per_position = input.shape[0] * input.shape[1] * prod(kernels) * input.element_size()
    if prod(kernels) == 1 or bytes_per_position * prod(out_shape) <= budget:
        return native_conv3d(input, weight, bias, stride, padding, dilation, groups)
    dz, dy, dx = out_shape
    positions = max(1, budget // bytes_per_position)
    height = min(dy, max(1, positions // dx))
    depth = min(dz, max(1, positions // (height * dx)))
    padded = F.pad(input, (padding[2], padding[2], padding[1], padding[1], padding[0], padding[0]))
    output = input.new_empty((input.shape[0], weight.shape[0], dz, dy, dx))
    for z in range(0, dz, depth):
        z_end = min(z + depth, dz)
        src_z = slice(z * stride[0], (z_end - 1) * stride[0] + effective[0])
        for y in range(0, dy, height):
            y_end = min(y + height, dy)
            src_y = slice(y * stride[1], (y_end - 1) * stride[1] + effective[1])
            slab = padded[:, :, src_z, src_y, :]
            output[:, :, z:z_end, y:y_end, :] = native_conv3d(slab, weight, bias, stride, 0, dilation, groups)
    return output
