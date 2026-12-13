import runmitos
import inspect

src = inspect.getsource(runmitos)
for i, l in enumerate(src.splitlines()):
    if any(k in l.lower() for k in ["png", "plot", "draw", "result."]):
        print(f"{i+1}: {l}")