from django.urls import path
from . import views

app_name = 'dna_analyzer'

urlpatterns = [
    path('', views.index, name='index'),
    path('api/analyze/', views.analyze_api, name='analyze_api'),
    path('history/', views.history, name='history'),
]
