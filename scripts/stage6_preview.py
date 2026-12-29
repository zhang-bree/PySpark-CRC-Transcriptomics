"""在本地将已导出的 PDF 渲染为 PNG 质检预览。"""
import struct,zlib,sys
from pathlib import Path
import pypdfium2 as pdfium

def png(a):
    h,w,_=a.shape
    def ch(label,data):
        z=label+data
        return struct.pack('>I',len(data))+z+struct.pack('>I',zlib.crc32(z)&0xffffffff)
    pixels=b''.join(b'\0'+v.tobytes() for v in a)
    return b'\x89PNG\r\n\x1a\n'+ch(b'IHDR',struct.pack('>2I5B',w,h,8,2,0,0,0))+ch(b'IDAT',zlib.compress(pixels))+ch(b'IEND',b'')
if __name__=='__main__':
    target=Path('logs/stage6_previews');target.mkdir(exist_ok=True)
    for path in Path('results/extension/stage6/figures').glob('*.pdf'):
        with pdfium.PdfDocument(path) as doc:
            page=doc[0]
            image=page.render(scale=1.12).to_numpy()
            (target/(path.stem+'.png')).write_bytes(png(image[:,:,[2,1,0]]))
    print('PDFs preview-rendered')
