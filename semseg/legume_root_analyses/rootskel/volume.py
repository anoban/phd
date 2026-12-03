import cv2
import numpy as np
from numpy.typing import NDArray
from params import PIXEL_SIZE_CENTIMETERS

image = cv2.imread("D:/1.tiff")
image = cv2.cvtColor(image, cv2.COLOR_BGR2GRAY)
image = cv2.bitwise_not(image)
blur = cv2.medianBlur(image, 5)
ret3, binary_image = cv2.threshold(blur, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
ret3, image = cv2.threshold(blur, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_TRIANGLE)
skeletonized_image = cv2.ximgproc.thinning(image)

distance_transform = cv2.distanceTransform(binary_image, cv2.DIST_L2, 5)

total_area = 0
for y in range(skeletonized_image.shape[0]):
    for x in range(skeletonized_image.shape[1]):
        if skeletonized_image[y, x] > 0:
            radius = distance_transform[y, x] * PIXEL_SIZE_CENTIMETERS
            area = np.pi * radius * radius
            total_area += area
RV = total_area * PIXEL_SIZE_CENTIMETERS
print("Root Volume (cm3)", RV)


def volume(skeletonized_image: NDArray[np.floating | np.integer]) -> float:
    """ """

    total_area = 0.000
    for y in range(skeletonized_image.shape[0]):
        for x in range(skeletonized_image.shape[1]):
            if skeletonized_image[y, x] > 0:
                radius = distance_transform[y, x] * PIXEL_SIZE_CENTIMETERS
                area = np.pi * radius * radius
                total_area += area
    return total_area * PIXEL_SIZE_CENTIMETERS
