from setuptools import setup

setup(
    name='amaru',
    version='0.2.1',
    description="Automatic Multiscale Analysis for Recommendation of AGN Models (amaru)",
    url='https://github.com/santiagobg/amaru_v01',
    author='Santiago Bernal',
    author_email='santiago.bernal.astro@gmail.com',  # Optional: add if you want to display a contact
    license='CC0 1.0 Universal (Public Domain Dedication)',
    packages=['amaru'],
    install_requires=[
        'ppxf==9.4.2',
        'numpy==2.2.6',
        'pandas==2.3.1',
        'PyWavelets==1.8.0',
        "sfdmap2",
        "extinction"
    ],
    classifiers=[
        'Development Status :: 1 - Planning',
        'Intended Audience :: Science/Research',
        'License :: OSI Approved :: MIT License',
        'Operating System :: POSIX :: Linux',
        'Programming Language :: Python :: 3.10',
    ],
)

