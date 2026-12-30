// Snow uses RenderPath3D exclusively. This kernel is loaded, never dispatched.
// See Renderer::prepareShaderCache for the affected Vulkan driver and scope.
[numthreads(8, 4, 1)]
void main() {}
