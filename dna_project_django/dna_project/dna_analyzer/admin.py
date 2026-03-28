from django.contrib import admin
from .models import AnalysisHistory


@admin.register(AnalysisHistory)
class AnalysisHistoryAdmin(admin.ModelAdmin):
    list_display = ('pk', 'sequence_snippet', 'seq_length', 'orf_count', 'gc_content', 'created_at')
    list_filter = ('created_at',)
    search_fields = ('sequence_snippet',)
    readonly_fields = ('created_at',)
    ordering = ('-created_at',)
