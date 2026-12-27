"""The page's first picture: two crops of renders/hero.jpg, one for wide screens and one for phones held upright."""
from pathlib import Path
from PIL import Image
H=Path(__file__).parent; im=Image.open(H.parent/'renders/hero.jpg').convert('RGB'); w,h=im.size; mid=.553*w      # the engine's axis in the picture
def save(name,box,size,q): im.crop([round(v) for v in box]).resize(size,Image.LANCZOS).save(H/name,quality=q,method=6); print(name,(H/name).stat().st_size)
save('first_land.webp',(0,0,w,h),(1920,round(1920*h/w)),78)
pw=h*.52; save('first_port.webp',(mid-pw/2,0,mid+pw/2,h),(799,1536),76)
