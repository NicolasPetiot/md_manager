# UV commands used to publish MD-manager patch
uv version --bump patch
uv build
#uv publish --index testpypi --token $UV_PUBLISH_TOKEN_TEST
#uv publish --token $UV_PUBLISH_TOKEN
